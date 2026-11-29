# ============================================================================
# 主要比较引擎：每个外部队列的共同完整病例样本上，同一套 5 折交叉拟合，
# 方法 × 4 种策略：
#   方法：DeepT2D（本框架主模型）与各经典/前沿评分（各自的 UKB 冻结版本）
#   策略（代码名 → 文中名称）：S0 冻结；S1 仅重估基线（1R）；S2 斜率+基线重校准（常规做法）；
#         S7 = 3R 迁移：Rescale（分数斜率，不惩罚）+ Refine（弹性网校正 δ）+ Rebaseline（重估基线）
#   3R 的 Refine 作用对象由 REFINE_MODE 决定："raw" 为方法自身预测变量；"components" 为 DeepT2D 各变量分量 f_j 与交互分量 g
# 预先指定的主要比较：DeepT2D+3R vs 各对比评分+S2。
# 汇总时以各折校准后的 t0 风险作为排序分数（跨折可比），bootstrap 为配对重抽样。
# ============================================================================

MAIN_METHOD <- "DeepT2D"
REFERENCE_METHOD <- "DeepT2D|S7"
REFINE_MODE <- Sys.getenv("T2D9_REFINE_MODE", "raw")

# 各方法用于 3R Refine 的“自身预测变量”
method_design_vars <- function(method, avail) {
  a2 <- if ("smoking" %in% avail) c(avail, "smoking_current") else avail
  base <- switch(
    method,
    DeepT2D = PREDICTORS, DeepSurv = PREDICTORS, SimpleCox = PREDICTORS,
    QDiabetes = c("age", "sex_numeric", "BMI", "smoking_current", "parent_binary", "treated_hypertension",
                  "baseline_cvd", "steroids"),
    QDiabetesC = c("age", "sex_numeric", "BMI", "glycated_haemoglobin", "smoking_current", "parent_binary",
                   "treated_hypertension", "baseline_cvd"),
    TOPICS6 = c("BMI","glucose","glycated_haemoglobin","smoking_current","family_any"),
    ARIC = c("age", "race_binary", "waist", "SBP", "height", "parent_binary", "triglycerides", "glucose", "hdl_cholesterol"),
    CDRS = c("age", "sex_numeric", "BMI", "family_cat3", if ("smoking" %in% avail) "smoking" else "smoking_current",
             "treated_hypertension", "steroids"),
    FOS = c("age", "sex_numeric", "parent_binary", "SBP", "BMI", "hdl_cholesterol", "triglycerides", "glucose"),
    SAHS = c("age", "sex_numeric", "race_binary", "glucose", "SBP", "hdl_cholesterol", "BMI", "family_any"),
    NCDRS = c("age", "sex_numeric", "waist", "BMI", "SBP", "family_any")   # 修正：原为 ChinaDRS，导致 NCDRS 的 3R 退化为再校准
  )
  ok <- vapply(base, function(v) v %in% PREDICTORS || v %in% a2 ||
                 (v == "race_binary" && "ethnic_group" %in% avail) ||
                 (v == "family_any" && any(c("parent_binary", "family_cat3") %in% avail)), logical(1))
  base[ok]
}

design_matrix <- function(d, vars) {
  X <- as.matrix(as.data.frame(lapply(d[, vars, drop = FALSE], as.numeric)))
  X[, apply(X, 2, function(z) length(unique(z)) > 1), drop = FALSE]
}

# DeepT2D 分量矩阵（f_j 与 g），用于 REFINE_MODE = "components"
component_matrix <- function(bundle, d) {
  tab <- bundle$components[[attr(d, "cohort_name")]]
  if (is.null(tab)) stop_bad("DeepT2D 缺少 %s 的分量", attr(d, "cohort_name"))
  M <- as.matrix(tab[match(as.character(d$id), as.character(tab$id)), grep("^(f_|g$)", names(tab)), drop = FALSE])
  M[, apply(M, 2, function(z) length(unique(z)) > 1), drop = FALSE]
}

build_method_inputs <- function(cohort, main, comparators, refine_mode = REFINE_MODE) {
  d <- cohort$data
  attr(d, "cohort_name") <- cohort$name
  avail <- COHORT_AVAIL[[cohort$name]]
  out <- list()
  out[[MAIN_METHOD]] <- list(score = model_score(main, d), map = frozen_mapping(main, cohort$name),
                             X = if (refine_mode == "components") component_matrix(main, d) else design_matrix(d, method_design_vars(MAIN_METHOD, avail)))
  assert_published_comparators(comparators)
  for (m in names(comparators)) {
    out[[m]] <- list(score = model_score(comparators[[m]], d), map = frozen_mapping(comparators[[m]], cohort$name),
                     X = design_matrix(d, method_design_vars(m, avail)))
  }
  out
}

fit_strategies_one <- function(inp, tr, te, time, event, t0, seed) {
  s_tr <- inp$score[tr]; s_te <- inp$score[te]
  ytr <- Surv(time[tr], event[tr])
  bh_of <- function(lp_tr) cox_basehaz_offset(time[tr], event[tr], lp_tr)
  risk <- function(lp, bh) risk_from_mapping(lp, 1, bh, t0)
  out <- list()
  out$S0 <- risk_from_mapping(s_te, inp$map$beta, inp$map$basehaz, t0)
  out$S1 <- risk(s_te, bh_of(s_tr))
  g <- coef(coxph(ytr ~ s_tr))[1]
  out$S2 <- risk(g * s_te, bh_of(g * s_tr))
  out$S7 <- tryCatch({
    XS_tr <- cbind(score = s_tr, inp$X[tr, , drop = FALSE]); XS_te <- cbind(score = s_te, inp$X[te, , drop = FALSE])
    set.seed(seed)
    cv <- suppressWarnings(glmnet::cv.glmnet(XS_tr, ytr, family = "cox", alpha = EN_ALPHA_TRANSFER, nfolds = 5,
                                             type.measure = "C", standardize = TRUE,
                                             penalty.factor = c(0, rep(1, ncol(XS_tr) - 1))))
    b <- as.numeric(coef(cv, s = "lambda.min"))
    risk(as.numeric(XS_te %*% b), bh_of(as.numeric(XS_tr %*% b)))
  }, error = function(e) out$S2)
  out
}

crossfit_all_methods <- function(cohort, inputs, k = 5L) {
  df <- cohort$data
  time <- df$diabetes_survival_time; event <- df$diabetes_event
  t0 <- choose_eval_horizon(time, event)
  folds <- make_stratified_folds(event, k, SEED + 31L)
  preds <- list()
  for (f in seq_len(k)) {
    te <- folds[[f]]; tr <- setdiff(seq_len(nrow(df)), te)
    for (m in names(inputs)) {
      st <- fit_strategies_one(inputs[[m]], tr, te, time, event, t0, SEED + f)
      for (s in names(st)) preds[[length(preds) + 1]] <- data.frame(Method = m, Strategy = s, row = te, risk = st[[s]])
    }
  }
  p <- bind_rows(preds) %>% arrange(Method, Strategy, row)
  p$id <- df$id[p$row]; p$time <- time[p$row]; p$event <- event[p$row]
  list(preds = p, t0 = t0)
}

comparison_metrics <- function(time, event, risk, t0, km_cens = NULL) {
  if (is.null(km_cens)) km_cens <- fit_censor_km(time, event)
  s <- qlogis(pmin(pmax(risk, 1e-8), 1 - 1e-8))
  cal <- calibration_ipcw(time, event, risk, t0, km_cens)
  obs <- km_risk(time, event, t0)
  c(C_index = calc_cindex(time, event, s), AUC_t0 = auc_time_t0(time, event, s, t0),
    Calibration_slope = unname(cal["Slope"]), CIL = unname(cal["CIL"]),
    OE_ratio = obs / mean(risk), Brier = brier_ipcw(time, event, risk, t0, km_cens))
}

evaluate_comparison <- function(cf, cohort_name, n_boot = 200L, workers = WORKERS, output_dir = NULL) {
  p <- cf$preds; t0 <- cf$t0
  keys <- unique(paste(p$Method, p$Strategy, sep = "|"))
  n <- length(unique(p$row))
  R <- sapply(keys, function(k) { z <- p[paste(p$Method, p$Strategy, sep = "|") == k, ]; z$risk[order(z$row)] })
  base <- p[p$Method == p$Method[1] & p$Strategy == p$Strategy[1], ]; base <- base[order(base$row), ]
  time <- base$time; event <- base$event
  one <- function(idx) {
    km <- fit_censor_km(time[idx], event[idx])
    m <- t(sapply(keys, function(k) comparison_metrics(time[idx], event[idx], R[idx, k], t0, km)))
    d <- sweep(m, 2, m[REFERENCE_METHOD, ], "-")   # 各方法 − 参照（本框架）
    list(m = m, d = d)
  }
  point <- one(seq_len(n))
  boot <- par_lapply(seq_len(n_boot), function(b) {
    set.seed(as.integer(SEED + b * 10007L))
    tryCatch(one(sample.int(n, n, replace = TRUE)), error = function(e) NULL)
  }, workers = workers)
  boot <- boot[!vapply(boot, is.null, logical(1))]
  if(length(boot)<.95*n_boot) stop("Too many failed paired bootstrap replicates")
  arr <- function(what) simplify2array(lapply(boot, `[[`, what))
  bm <- arr("m"); bd <- arr("d")
  tab <- function(pt, ba, prefix) bind_rows(lapply(rownames(pt), function(k) bind_rows(lapply(colnames(pt), function(v) {
    x <- ba[k, v, ]; x <- x[is.finite(x)]
    if(length(x)<.95*n_boot) stop("Too many non-finite bootstrap estimates: ",k," ",v)
    data.frame(Key = k, Metric = paste0(prefix, v), Estimate = pt[k, v],
               Bootstrap_valid = length(x),
               SE = if (length(x) > 1) sd(x) else NA_real_,
               Lower_95 = if (length(x) >= 20) quantile(x, .025, names = FALSE) else NA_real_,
               Upper_95 = if (length(x) >= 20) quantile(x, .975, names = FALSE) else NA_real_)
  }))))
  res <- bind_rows(tab(point$m, bm, ""), tab(point$d, bd, "Diff_vs_reference_")) %>%
    tidyr::separate(Key, c("Method", "Strategy"), sep = "\\|") %>%
    mutate(Cohort = cohort_name, Horizon_years = t0, N = n, Events = sum(event), .before = 1)
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    write_csv(res, file.path(output_dir, "comparison_metrics_with_95CI.csv"))
    write_csv(p %>% select(id, time, event, Method, Strategy, risk), file.path(output_dir, "crossfitted_predictions.csv"))
  }
  res
}

# Bootstrap all requested methods in this submission version; no historical results are reused.
