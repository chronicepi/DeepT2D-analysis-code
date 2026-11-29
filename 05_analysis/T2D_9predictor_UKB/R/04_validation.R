# ============================================================================
# 内部验证（UKB）与外部验证（主分析：区间中点；敏感性：区间删失）
# ============================================================================


fit_model <- function(model, df, label, fold_group = NULL, seed = SEED, workers = 1L) {
  if (model == "Ensemble") {
    tune <- tune_model_grid(df, seed = seed, fold_group = fold_group, workers = workers)
    fit_ensemble_bundle(df, tune, label)
  } else if (model == "SimpleCox") {
    fit_simple_cox_bundle(df, label)
  } else stop_bad("未知模型 %s", model)
}

# ------------------------- 内部验证：重复分层划分 ---------------------------

internal_split_validate <- function(model, df, n_repeats, output_dir, t0 = HORIZON_YEARS,
                                    train_frac = 0.7, workers = WORKERS) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  ckpt_dir <- file.path(output_dir, "checkpoints")
  dir.create(ckpt_dir, showWarnings = FALSE)
  run_one <- function(i) {
    ckpt <- file.path(ckpt_dir, sprintf("split_%03d.rds", i))
    if (file.exists(ckpt)) return(readRDS(ckpt))
    seed <- SEED + i * 1009L
    ans <- tryCatch({
      sp <- make_stratified_split(df$diabetes_event, train_frac, seed)
      tr <- df[sp$train, , drop = FALSE]
      te <- df[sp$test, , drop = FALSE]
      b <- fit_model(model, tr, paste0("UKB_split_", i), seed = seed * 17L)
      met <- evaluate_bundle(b, te, t0, "Internal_test")
      score <- model_score(b, te)
      risk <- risk_from_mapping(score, b$calib_dev$beta, b$calib_dev$basehaz, t0)
      extra <- if (model == "Ensemble") {
        base_c <- vapply(predict_ensemble_bundle(b, te)$base_lp, function(x) {
          calc_cindex(te$diabetes_survival_time, te$diabetes_event, x)
        }, numeric(1))
        c(setNames(as.list(base_c), paste0(names(base_c), "_C_index")),
          Winsor_p = b$diagnostics$tuning$selected$winsor_p,
          EN_alpha = b$glmnet_params$en_alpha)
      } else list()
      list(
        status = "success",
        row = bind_cols(data.frame(Repeat = i, Seed = seed, Train_n = nrow(tr), Train_events = sum(tr$diabetes_event),
                                   Test_n = nrow(te), Test_events = sum(te$diabetes_event)),
                        as.data.frame(extra), met),
        curve = calibration_curve(te$diabetes_survival_time, te$diabetes_event, risk, t0, paste0("Repeat_", i))
      )
    }, error = function(e) list(status = "failed", row = data.frame(Repeat = i, Seed = seed, Error = conditionMessage(e))))
    if (identical(ans$status, "success")) saveRDS(ans, ckpt)
    ans
  }
  res <- par_lapply(seq_len(n_repeats), run_one, workers = workers)
  rows <- bind_rows(lapply(res, `[[`, "row"))
  ok <- vapply(res, function(z) identical(z$status, "success"), logical(1))
  if (!any(ok)) stop_bad("%s 内部验证全部失败：%s", model, paste(unique(rows$Error), collapse = "; "))
  rows_ok <- bind_rows(lapply(res[ok], `[[`, "row"))
  summary <- summarise_draws(rows_ok, c("Repeat", "Seed", "Train_n", "Train_events", "Test_n", "Test_events", "Horizon_years"))
  write_csv(rows, file.path(output_dir, "internal_split_repeats.csv"))
  write_csv(summary, file.path(output_dir, "internal_split_summary.csv"))
  write_csv(bind_rows(lapply(res[ok], `[[`, "curve")), file.path(output_dir, "internal_split_calibration_curves.csv"))
  list(repeats = rows, summary = summary, method = sprintf("%d repeated stratified %d/%d splits", n_repeats, 100 * train_frac, 100 - 100 * train_frac))
}

# ------------------- 内部验证：完整重拟合 bootstrap（乐观度校正） -----------

internal_bootstrap_validate <- function(model, df, final_bundle, n_boot, output_dir,
                                        t0 = HORIZON_YEARS, workers = WORKERS) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  ckpt_dir <- file.path(output_dir, "checkpoints")
  dir.create(ckpt_dir, showWarnings = FALSE)
  apparent <- metric_vector_from_row(evaluate_bundle(final_bundle, df, t0, "Apparent"))
  run_one <- function(b) {
    ckpt <- file.path(ckpt_dir, sprintf("bootstrap_%03d.rds", b))
    if (file.exists(ckpt)) return(readRDS(ckpt))
    seed <- as.integer(SEED + b * 10007L)
    ans <- tryCatch({
      set.seed(seed)
      src <- sample.int(nrow(df), nrow(df), replace = TRUE)
      boot <- df[src, , drop = FALSE]
      boot$id <- paste0(boot$id, "_", seq_along(src))
      bb <- fit_model(model, boot, paste0("UKB_boot_", b),
                      fold_group = if (model == "Ensemble") src else NULL, seed = seed * 17L)
      m_boot <- metric_vector_from_row(evaluate_bundle(bb, boot, t0, "Bootstrap_apparent"))
      m_orig <- metric_vector_from_row(evaluate_bundle(bb, df, t0, "Bootstrap_model_on_original"))
      row <- data.frame(Bootstrap = b, Seed = seed, Status = "success")
      for (v in names(m_boot)) {
        row[[paste0("Bootstrap_apparent_", v)]] <- m_boot[[v]]
        row[[paste0("Original_", v)]] <- m_orig[[v]]
        row[[paste0("Optimism_", v)]] <- m_boot[[v]] - m_orig[[v]]
      }
      list(status = "success", row = row)
    }, error = function(e) list(status = "failed", row = data.frame(Bootstrap = b, Seed = seed, Status = "failed", Error = conditionMessage(e))))
    if (identical(ans$status, "success")) saveRDS(ans, ckpt)
    ans
  }
  res <- par_lapply(seq_len(n_boot), run_one, workers = workers)
  draws <- bind_rows(lapply(res, `[[`, "row"))
  valid <- draws %>% filter(Status == "success")
  metrics <- c("C_index", "AUC_t0", "CIL_t0", "Calibration_slope_t0", "Global_calibration_slope", "Brier_t0", "IBS_0_t0")
  summary <- bind_rows(lapply(metrics, function(v) {
    opt <- valid[[paste0("Optimism_", v)]]
    opt <- opt[is.finite(opt)]
    corrected <- apparent[[v]] - opt
    data.frame(
      Metric = v, Apparent = apparent[[v]],
      Mean_optimism = if (length(opt)) mean(opt) else NA_real_,
      Optimism_corrected = if (length(opt)) apparent[[v]] - mean(opt) else NA_real_,
      Lower_95 = if (length(opt) >= 20) quantile(corrected, .025, names = FALSE) else NA_real_,
      Upper_95 = if (length(opt) >= 20) quantile(corrected, .975, names = FALSE) else NA_real_,
      Valid_bootstrap = length(opt), Bootstrap_requested = n_boot
    )
  }))
  write_csv(draws, file.path(output_dir, "internal_bootstrap_draws.csv"))
  write_csv(summary, file.path(output_dir, "internal_bootstrap_optimism_corrected.csv"))
  list(draws = draws, summary = summary, method = sprintf("%d complete-refit bootstrap resamples (optimism correction)", n_boot))
}

# ------------------------- 外部验证：主分析（中点） -------------------------

# 经典评分的队列专属版本各有自己的 UKB 映射（calib_by_cohort）
frozen_mapping <- function(bundle, cohort = NULL) {
  cd <- if (!is.null(cohort) && !is.null(bundle$calib_by_cohort[[cohort]])) bundle$calib_by_cohort[[cohort]] else bundle$calib_dev
  list(beta = cd$beta, basehaz = cd$basehaz)
}

# 给定预后分数，计算 A 冻结 / B 基线重校准 / C 完全重校准三种映射的指标
external_metrics_from_score <- function(time, event, score, frozen, t0, include_ibs = TRUE, curves = FALSE) {
  recal <- fit_recalibration_mappings(time, event, score, frozen$beta)
  maps <- list(A_Frozen = frozen, B_Baseline_recalibration = recal$baseline, C_Full_recalibration = recal$full)
  auc <- auc_time_t0(time, event, score, t0)
  risks <- lapply(maps, function(m) risk_from_mapping(score, m$beta, m$basehaz, t0))
  metrics <- bind_rows(lapply(names(maps), function(nm) {
    metric_row(time, event, score, risks[[nm]], maps[[nm]]$beta, maps[[nm]]$basehaz, t0, nm,
               auc_t0 = auc, include_ibs = include_ibs)
  }))
  cur <- if (curves) bind_rows(lapply(names(risks), function(nm) calibration_curve(time, event, risks[[nm]], t0, nm))) else NULL
  list(metrics = metrics, risks = risks, curves = cur, maps = maps)
}

weighted_mean_safe <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) NA_real_ else sum(x[ok] * w[ok]) / sum(w[ok])
}

# Ensemble − Simple Cox 的配对差异（冻结模型）
paired_differences <- function(time, event, score_e, risk_e, score_s, risk_s, t0) {
  z <- ipcw_binary_data(time, event, t0)
  keep <- z$keep
  d <- risk_e[keep] - risk_s[keep]; y <- z$y[keep]; w <- z$w[keep]
  data.frame(
    Delta_C_index = calc_cindex(time, event, score_e) - calc_cindex(time, event, score_s),
    Delta_AUC_t0 = auc_time_t0(time, event, score_e, t0) - auc_time_t0(time, event, score_s, t0),
    Delta_Brier_t0 = brier_ipcw(time, event, risk_e, t0) - brier_ipcw(time, event, risk_s, t0),
    IDI_t0 = weighted_mean_safe(d[y == 1L], w[y == 1L]) - weighted_mean_safe(d[y == 0L], w[y == 0L]),
    Continuous_NRI_t0 = weighted_mean_safe(sign(d[y == 1L]), w[y == 1L]) + weighted_mean_safe(-sign(d[y == 0L]), w[y == 0L])
  )
}

ci_table <- function(point, draws, by = character()) {
  metric_cols <- setdiff(names(point)[vapply(point, is.numeric, logical(1))], c(by, "Horizon_years", "Bootstrap"))
  bind_rows(lapply(seq_len(nrow(point)), function(i) {
    key <- point[i, by, drop = FALSE]
    sub <- if (length(by)) {
      draws[Reduce(`&`, lapply(by, function(b) draws[[b]] == key[[b]])), , drop = FALSE]
    } else draws
    bind_rows(lapply(metric_cols, function(v) {
      x <- sub[[v]][is.finite(sub[[v]])]
      cbind(key, data.frame(
        Metric = v, Estimate = point[[v]][i],
        Lower_95 = if (length(x) >= 20) quantile(x, .025, names = FALSE) else NA_real_,
        Upper_95 = if (length(x) >= 20) quantile(x, .975, names = FALSE) else NA_real_,
        Valid_bootstrap = length(x)
      ))
    }))
  }))
}

net_benefit_ipcw <- function(time, event, risk, thresholds, t0) {
  z <- ipcw_binary_data(time, event, t0)
  n <- length(time)
  vapply(thresholds, function(pt) {
    pos <- risk >= pt
    sum(z$w * (z$y == 1L) * pos) / n - sum(z$w * (z$y == 0L) * pos) / n * pt / (1 - pt)
  }, numeric(1))
}

# 外部验证对任意模型集合通用；配对差异以 REFERENCE_MODEL（Simple Cox）为参照。
REFERENCE_MODEL <- "SimpleCox"
MODEL_LABELS <- c(
  Ensemble = "Ensemble", SimpleCox = "Simple Cox", SplineIntCox = "Spline-interaction Cox",
  XGBoostCox = "XGBoost-Cox", DeepSurv = "DeepSurv", CoxSE = "CoxSE", SuperLearner = "Super Learner",
  SurvivalBoost = "SurvivalBoost", aorsf = "Oblique RSF"
)
MODEL_COLOURS <- c(
  "Ensemble" = "#D1007F", "Simple Cox" = "#2166AC", "Spline-interaction Cox" = "#1B9E77",
  "XGBoost-Cox" = "#E6AB02", "DeepSurv" = "#7570B3", "CoxSE" = "#A6761D",
  "Super Learner" = "#E7298A", "SurvivalBoost" = "#66A61E", "Oblique RSF" = "#666666",
  "Treat all" = "grey40", "Treat none" = "grey75"
)
model_label <- function(m) ifelse(m %in% names(MODEL_LABELS), MODEL_LABELS[m], m)

with_cohort_attr <- function(cohort) {
  df <- cohort$data
  attr(df, "cohort_name") <- cohort$name
  df
}

external_validate_midpoint <- function(cohort, bundles, output_dir, n_boot = N_EXTERNAL_BOOT,
                                       workers = WORKERS, ref = REFERENCE_MODEL) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  df <- with_cohort_attr(cohort)
  time <- df$diabetes_survival_time
  event <- df$diabetes_event
  t0 <- choose_eval_horizon(time, event)
  scores <- lapply(bundles, model_score, df = df)
  frozen <- lapply(bundles, frozen_mapping, cohort = cohort$name)
  model_names <- names(bundles)
  others <- setdiff(model_names, ref)
  ens_base_c <- if ("Ensemble" %in% model_names && inherits(bundles$Ensemble, "t2d9_ensemble_bundle")) {
    vapply(predict_ensemble_bundle(bundles$Ensemble, df)$base_lp, function(x) calc_cindex(time, event, x), numeric(1))
  } else NULL
  rm(bundles)   # 以下闭包只引用分数与映射，避免 future 序列化巨大的模型对象

  point <- lapply(model_names, function(m) external_metrics_from_score(time, event, scores[[m]], frozen[[m]], t0, TRUE, TRUE))
  names(point) <- model_names
  point_metrics <- bind_rows(lapply(names(point), function(m) mutate(point[[m]]$metrics, Model = m, .before = 1)))
  pairs_for <- function(tt, ee, idx, risks) bind_rows(lapply(others, function(m) {
    mutate(paired_differences(tt, ee, scores[[m]][idx], risks[[m]], scores[[ref]][idx], risks[[ref]], t0),
           Model = m, Reference = ref, .before = 1)
  }))
  point_pair <- pairs_for(time, event, seq_along(time), lapply(point, function(p) p$risks$A_Frozen))

  run_one <- function(b) {
    set.seed(as.integer(SEED + b * 10007L))
    idx <- sample.int(nrow(df), nrow(df), replace = TRUE)
    tt <- time[idx]; ee <- event[idx]
    tryCatch({
      mm <- lapply(model_names, function(m) external_metrics_from_score(tt, ee, scores[[m]][idx], frozen[[m]], t0, TRUE, FALSE))
      names(mm) <- model_names
      list(metrics = mutate(bind_rows(lapply(names(mm), function(m) mutate(mm[[m]]$metrics, Model = m, .before = 1))), Bootstrap = b),
           pair = mutate(pairs_for(tt, ee, idx, lapply(mm, function(p) p$risks$A_Frozen)), Bootstrap = b))
    }, error = function(e) NULL)
  }
  boot <- if (n_boot > 0) par_lapply(seq_len(n_boot), run_one, workers = workers) else list()
  boot <- boot[!vapply(boot, is.null, logical(1))]
  boot_metrics <- bind_rows(lapply(boot, `[[`, "metrics"))
  boot_pair <- bind_rows(lapply(boot, `[[`, "pair"))

  ci <- ci_table(point_metrics, if (nrow(boot_metrics)) boot_metrics else point_metrics[0, ], c("Model", "Method")) %>%
    mutate(Cohort = cohort$name, Horizon_years = t0, .before = 1)
  ci_pair <- ci_table(point_pair, if (nrow(boot_pair)) boot_pair else point_pair[0, ], c("Model", "Reference")) %>%
    mutate(Cohort = cohort$name, Horizon_years = t0, .before = 1)

  curves <- bind_rows(lapply(names(point), function(m) mutate(point[[m]]$curves, Model = m, .before = 1)))
  thresholds <- seq(0.005, 0.20, by = 0.005)
  dca <- bind_rows(
    bind_rows(lapply(names(point), function(m) data.frame(
      Threshold = thresholds, Model = model_label(m),
      Net_benefit = net_benefit_ipcw(time, event, point[[m]]$risks$A_Frozen, thresholds, t0)))),
    data.frame(Threshold = thresholds, Model = "Treat all",
               Net_benefit = net_benefit_ipcw(time, event, rep(1, length(time)), thresholds, t0)),
    data.frame(Threshold = thresholds, Model = "Treat none", Net_benefit = 0)
  )
  preds <- data.frame(id = df$id, time = time, event = event)
  for (m in model_names) {
    preds[[paste0(m, "_score")]] <- scores[[m]]
    preds[[paste0(m, "_risk_frozen")]] <- point[[m]]$risks$A_Frozen
  }
  if (!is.null(ens_base_c)) {
    write_csv(data.frame(Base_model = names(ens_base_c), C_index = ens_base_c), file.path(output_dir, "ensemble_base_model_cindex.csv"))
  }
  write_csv(cohort$audit, file.path(output_dir, "cohort_audit.csv"))
  write_csv(point_metrics, file.path(output_dir, "point_metrics.csv"))
  write_csv(ci, file.path(output_dir, "metrics_with_95CI.csv"))
  write_csv(ci_pair, file.path(output_dir, "paired_vs_SimpleCox_95CI.csv"))
  write_csv(boot_metrics, file.path(output_dir, "bootstrap_draws_metrics.csv"))
  write_csv(boot_pair, file.path(output_dir, "bootstrap_draws_paired.csv"))
  write_csv(curves, file.path(output_dir, "calibration_curves.csv"))
  write_csv(dca, file.path(output_dir, "DCA_frozen_models.csv"))
  write_csv(preds, file.path(output_dir, "participant_predictions.csv"))
  save_external_figures(curves, dca, cohort$name, t0, output_dir)
  list(ci = ci, ci_pair = ci_pair, horizon = t0, n_boot_valid = length(boot))
}

# ---------------------- 外部验证：区间删失敏感性分析 ------------------------

external_validate_interval <- function(cohort, bundles, output_dir, n_boot = N_INTERVAL_BOOT,
                                       workers = WORKERS, ref = REFERENCE_MODEL) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  df <- with_cohort_attr(cohort)
  L <- df$interval_L; R <- df$interval_R
  # 评估时点与主分析一致，保证可比
  t0 <- choose_eval_horizon(df$diabetes_survival_time, df$diabetes_event)
  scores <- lapply(bundles, model_score, df = df)
  risks <- lapply(names(bundles), function(m) {
    fm <- frozen_mapping(bundles[[m]], cohort$name)
    risk_from_mapping(scores[[m]], fm$beta, fm$basehaz, t0)
  })
  model_names <- names(bundles)
  names(risks) <- model_names
  others <- setdiff(model_names, ref)
  rm(bundles)   # 闭包只引用分数与风险

  one_sample <- function(idx) {
    LL <- L[idx]; RR <- R[idx]
    fit <- turnbull_fit(LL, RR)
    met <- bind_rows(lapply(model_names, function(m) {
      mutate(interval_metric_row(LL, RR, scores[[m]][idx], risks[[m]][idx], t0, "A_Frozen", fit), Model = m, .before = 1)
    }))
    p <- prob_event_by_t0(LL, RR, t0, fit)
    g <- function(m, v) met[[v]][met$Model == m]
    pr <- bind_rows(lapply(others, function(m) data.frame(
      Model = m, Reference = ref,
      Delta_C_index = g(m, "C_index") - g(ref, "C_index"),
      Delta_AUC_t0 = g(m, "AUC_t0") - g(ref, "AUC_t0"),
      Delta_Brier_t0 = g(m, "Brier_t0") - g(ref, "Brier_t0"),
      IDI_t0 = weighted_mean_safe(risks[[m]][idx] - risks[[ref]][idx], p) -
        weighted_mean_safe(risks[[m]][idx] - risks[[ref]][idx], 1 - p)
    )))
    list(metrics = met, pair = pr)
  }
  point <- one_sample(seq_len(nrow(df)))
  run_one <- function(b) {
    set.seed(as.integer(SEED + b * 10007L))
    out <- tryCatch(one_sample(sample.int(nrow(df), nrow(df), replace = TRUE)), error = function(e) NULL)
    if (is.null(out)) return(NULL)
    list(metrics = mutate(out$metrics, Bootstrap = b), pair = mutate(out$pair, Bootstrap = b))
  }
  boot <- if (n_boot > 0) par_lapply(seq_len(n_boot), run_one, workers = workers) else list()
  boot <- boot[!vapply(boot, is.null, logical(1))]
  bm <- bind_rows(lapply(boot, `[[`, "metrics"))
  bp <- bind_rows(lapply(boot, `[[`, "pair"))
  ci <- ci_table(point$metrics, if (nrow(bm)) bm else point$metrics[0, ], c("Model", "Method")) %>%
    mutate(Cohort = cohort$name, Horizon_years = t0, .before = 1)
  ci_pair <- ci_table(point$pair, if (nrow(bp)) bp else point$pair[0, ], c("Model", "Reference")) %>%
    mutate(Cohort = cohort$name, Horizon_years = t0, .before = 1)
  curves <- bind_rows(lapply(model_names, function(m) {
    mutate(calibration_curve_interval(L, R, risks[[m]], t0, "A_Frozen"), Model = m, .before = 1)
  }))
  write_csv(point$metrics, file.path(output_dir, "point_metrics.csv"))
  write_csv(ci, file.path(output_dir, "metrics_with_95CI.csv"))
  write_csv(ci_pair, file.path(output_dir, "paired_vs_SimpleCox_95CI.csv"))
  write_csv(bm, file.path(output_dir, "bootstrap_draws_metrics.csv"))
  write_csv(curves, file.path(output_dir, "calibration_curves_turnbull.csv"))
  write_csv(
    data.frame(Cohort = cohort$name, N = nrow(df), Events = sum(is.finite(R)),
               Median_interval_width_years = median(R[is.finite(R)] - L[is.finite(R)]),
               Events_exact_date = sum(is.finite(R) & R == L)),
    file.path(output_dir, "interval_structure.csv")
  )
  list(ci = ci, ci_pair = ci_pair, horizon = t0, n_boot_valid = length(boot))
}

# ------------------------------ 图 ------------------------------------------

save_external_figures <- function(curves, dca, cohort_name, t0, output_dir) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(NULL))
  library(ggplot2)
  fig <- file.path(output_dir, "figures")
  dir.create(fig, showWarnings = FALSE)
  cc <- curves %>% filter(Method %in% c("A_Frozen", "C_Full_recalibration")) %>%
    mutate(Model = model_label(Model),
           Method = recode(Method, A_Frozen = "Frozen", C_Full_recalibration = "Full recalibration"))
  lim <- 1.05 * max(0.02, cc$Mean_Predicted, cc$Observed, na.rm = TRUE)
  p <- ggplot(cc, aes(Mean_Predicted, Observed, colour = Model, linetype = Method)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = 2) +
    geom_line(linewidth = .7) + geom_point(size = 1.3) +
    scale_colour_manual(values = MODEL_COLOURS) +
    coord_equal(xlim = c(0, lim), ylim = c(0, lim)) +
    labs(title = sprintf("%s: %.1f-year calibration", cohort_name, t0),
         x = "Mean predicted risk", y = "Observed risk (Kaplan-Meier)", colour = NULL, linetype = NULL) +
    theme_classic(base_size = 12) + theme(legend.position = "bottom")
  ggsave(file.path(fig, "calibration.png"), p, width = 7.5, height = 7.5, dpi = 300)
  ggsave(file.path(fig, "calibration.pdf"), p, width = 7.5, height = 7.5)
  lt <- setNames(rep("solid", length(unique(dca$Model))), unique(dca$Model))
  lt[c("Treat all", "Treat none")] <- c("longdash", "dashed")
  p2 <- ggplot(dca, aes(Threshold * 100, Net_benefit, colour = Model, linetype = Model)) +
    geom_line(linewidth = .7) +
    scale_colour_manual(values = MODEL_COLOURS) + scale_linetype_manual(values = lt) +
    coord_cartesian(ylim = c(-0.01, max(dca$Net_benefit, na.rm = TRUE) * 1.1)) +
    labs(title = sprintf("%s: decision curve at %.1f years", cohort_name, t0),
         x = "Risk threshold (%)", y = "Net benefit", colour = NULL, linetype = NULL) +
    theme_classic(base_size = 12) + theme(legend.position = "bottom")
  ggsave(file.path(fig, "DCA.png"), p2, width = 8, height = 6, dpi = 300)
  ggsave(file.path(fig, "DCA.pdf"), p2, width = 8, height = 6)
  invisible(NULL)
}
