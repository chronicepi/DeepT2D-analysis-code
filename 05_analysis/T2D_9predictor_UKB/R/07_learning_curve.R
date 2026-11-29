# ============================================================================
# 学习曲线：本地更新最少需要多少事件？
#
# 每个外部队列的共同样本：
#   1) 分层留出 30% 作为固定测试集（不参与任何更新），其余 70% 为“本地数据池”；
#   2) 从数据池中随机抽取恰含 m 个事件的样本，并按池内事件率配上非事件者；
#   3) 用该样本更新各方法，在固定测试集上评估；
#   4) 外层 n_outer 次不同测试/数据池划分，每个 m 内层抽样 n_inner 次。
#
# 比较：本框架 DeepSurv 的 S0（冻结，不用本地数据）、S1、S2、S7；
#       Simple Cox 与 4 个经典评分的 S2（常规重校准）；只用本地样本的 9 变量弹性网 Cox。
# “可用”预先定义：O/E∈[0.8,1.25] 且校准斜率∈[0.8,1.2]；部署门槛 = ≥90% 重复满足时的最小 m
# （且更大的 m 也都满足）。
# ============================================================================

LC_OE_RANGE <- c(0.8, 1.25)
LC_SLOPE_RANGE <- c(0.8, 1.2)
LC_PASS_PROP <- 0.90

lc_eval_risk <- function(risk, time, event, t0) {
  km <- fit_censor_km(time, event)
  s <- qlogis(pmin(pmax(risk, 1e-8), 1 - 1e-8))
  cal <- calibration_ipcw(time, event, risk, t0, km)
  c(C_index = calc_cindex(time, event, s), Calibration_slope = unname(cal["Slope"]),
    OE_ratio = km_risk(time, event, t0) / mean(risk), Brier = brier_ipcw(time, event, risk, t0, km))
}

learning_curve_cohort <- function(cohort, inputs, output_dir,
                                  m_grid = c(10, 20, 30, 50, 75, 100, 150, 200, 300, 500),
                                  n_outer = 5L, n_inner = 20L, test_frac = 0.30, workers = WORKERS) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  df <- cohort$data
  time <- df$diabetes_survival_time; event <- df$diabetes_event
  t0 <- choose_eval_horizon(time, event)
  X9 <- as.matrix(df[, PREDICTORS])
  splits <- lapply(seq_len(n_outer), function(o) make_stratified_split(event, 1 - test_frac, SEED + 500L + o))
  tasks <- list()
  for (o in seq_len(n_outer)) {
    ev_pool <- sum(event[splits[[o]]$train])
    for (m in c(m_grid[m_grid < ev_pool], ev_pool)) for (i in seq_len(n_inner)) {
      if (m == ev_pool && i > 1) next
      tasks[[length(tasks) + 1]] <- list(outer = o, m = m, inner = i, full = m == ev_pool)
    }
  }
  run_one <- function(k) {
    tk <- tasks[[k]]
    seed <- as.integer(SEED + tk$outer * 100003L + tk$m * 101L + tk$inner)
    set.seed(seed)
    pool <- splits[[tk$outer]]$train; test <- splits[[tk$outer]]$test
    ev <- pool[event[pool] == 1L]; ne <- pool[event[pool] == 0L]
    idx <- if (tk$full) pool else c(sample(ev, tk$m), sample(ne, min(round(tk$m * length(ne) / length(ev)), length(ne))))
    rows <- list()
    add <- function(label, risk) {
      v <- tryCatch(lc_eval_risk(risk, time[test], event[test], t0), error = function(e) NULL)
      rows[[length(rows) + 1]] <<- data.frame(Strategy = label, Failed = is.null(v),
                                              if (is.null(v)) data.frame() else as.list(v))
    }
    for (m in names(inputs)) {
      st <- tryCatch(fit_strategies_one(inputs[[m]], idx, test, time, event, t0, seed), error = function(e) NULL)
      if (is.null(st)) { rows[[length(rows) + 1]] <- data.frame(Strategy = paste0(m, "|S2"), Failed = TRUE); next }
      keep <- if (m == MAIN_METHOD) c("S0", "S1", "S2", "S7") else "S2"
      for (s in keep) add(paste(m, s, sep = "|"), st[[s]])
      if (m == MAIN_METHOD) {
        # 自适应部署规则：先在本地样本上检查冻结模型的校准斜率（Cox 回归于冻结线性预测值）。
        # 斜率在 0.8–1.2 内 → 只重估基线（S1）；否则 → S7。
        lp0 <- inputs[[m]]$map$beta * inputs[[m]]$score[idx]
        sl <- tryCatch(unname(coef(coxph(Surv(time[idx], event[idx]) ~ lp0))[1]), error = function(e) NA_real_)
        choice <- if (is.finite(sl) && sl >= 0.8 && sl <= 1.2) "S1" else "S7"
        add("DeepT2D|Adaptive", st[[choice]])
        rows[[length(rows)]]$Adaptive_choice <- choice
        rows[[length(rows)]]$Local_frozen_slope <- sl
      }
    }
    local <- tryCatch({
      set.seed(seed + 1L)
      cv <- suppressWarnings(glmnet::cv.glmnet(X9[idx, ], Surv(time[idx], event[idx]), family = "cox",
                                               alpha = EN_ALPHA_TRANSFER, nfolds = 5, type.measure = "C"))
      b <- as.numeric(coef(cv, s = "lambda.min"))
      lp_tr <- as.numeric(X9[idx, ] %*% b)
      risk_from_mapping(as.numeric(X9[test, ] %*% b), 1, cox_basehaz_offset(time[idx], event[idx], lp_tr), t0)
    }, error = function(e) NULL)
    if (is.null(local)) rows[[length(rows) + 1]] <- data.frame(Strategy = "Local-only 9-var Cox", Failed = TRUE) else
      add("Local-only 9-var Cox", local)
    bind_rows(rows) %>% mutate(Outer = tk$outer, Events = tk$m, Inner = tk$inner, Full_pool = tk$full,
                               Update_n = length(idx), .before = 1)
  }
  res <- bind_rows(par_lapply(seq_along(tasks), run_one, workers = workers)) %>%
    mutate(Cohort = cohort$name, Horizon_years = t0, .before = 1)
  res$Calibration_usable <- with(res, OE_ratio >= LC_OE_RANGE[1] & OE_ratio <= LC_OE_RANGE[2] &
                                   Calibration_slope >= LC_SLOPE_RANGE[1] & Calibration_slope <= LC_SLOPE_RANGE[2])
  # 次要标准：只看 O/E（受测试集噪声影响较小）
  res$OE_usable <- with(res, OE_ratio >= LC_OE_RANGE[1] & OE_ratio <= LC_OE_RANGE[2])
  c_frozen <- mean(res$C_index[res$Strategy == "DeepT2D|S0"], na.rm = TRUE)
  c_full <- mean(res$C_index[res$Strategy == "DeepT2D|S7" & res$Full_pool], na.rm = TRUE)
  summ <- res %>% group_by(Cohort, Horizon_years, Strategy, Events, Full_pool) %>%
    summarise(Reps = n(), Failed = sum(Failed, na.rm = TRUE), Update_n_median = median(Update_n),
              C_median = median(C_index, na.rm = TRUE), C_q10 = quantile(C_index, .10, na.rm = TRUE),
              C_q90 = quantile(C_index, .90, na.rm = TRUE),
              Slope_median = median(Calibration_slope, na.rm = TRUE), Slope_q10 = quantile(Calibration_slope, .10, na.rm = TRUE),
              Slope_q90 = quantile(Calibration_slope, .90, na.rm = TRUE),
              OE_median = median(OE_ratio, na.rm = TRUE), OE_q10 = quantile(OE_ratio, .10, na.rm = TRUE),
              OE_q90 = quantile(OE_ratio, .90, na.rm = TRUE),
              Prop_calibration_usable = mean(Calibration_usable %in% TRUE),
              Prop_OE_usable = mean(OE_usable %in% TRUE),
              Prop_adaptive_chose_S7 = if ("Adaptive_choice" %in% names(cur_data())) mean(Adaptive_choice == "S7", na.rm = TRUE) else NA_real_,
              .groups = "drop") %>%
    mutate(C_frozen_DeepT2D = c_frozen, C_full_pool_S7 = c_full)
  first_stable <- function(events, ok) {
    k <- which(rev(cumprod(rev(ok))) == 1)
    if (length(k)) events[min(k)] else NA_real_
  }
  thresholds <- summ %>% filter(!Full_pool, Strategy != "DeepT2D|S0") %>%
    group_by(Cohort, Strategy) %>% arrange(Events, .by_group = TRUE) %>%
    summarise(Min_events_calibration_usable_90pct = first_stable(Events, Prop_calibration_usable >= LC_PASS_PROP),
              Min_events_OE_usable_90pct = first_stable(Events, Prop_OE_usable >= LC_PASS_PROP),
              Min_events_C_above_frozen_DeepT2D = first_stable(Events, C_median > first(C_frozen_DeepT2D)),
              Min_events_C_within_0.01_of_full_S7 = first_stable(Events, C_median >= first(C_full_pool_S7) - 0.01),
              Max_events_tested = max(Events), .groups = "drop")
  write_csv(res, file.path(output_dir, "learning_curve_replicates.csv"))
  write_csv(summ, file.path(output_dir, "learning_curve_summary.csv"))
  write_csv(thresholds, file.path(output_dir, "learning_curve_thresholds.csv"))
  list(summary = summ, thresholds = thresholds)
}
