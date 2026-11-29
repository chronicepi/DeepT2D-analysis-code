# ============================================================================
# 候选模型“动物园”：把 UKB 模型比较中选出的方法在完整 UKB 上重拟合并冻结，
# 统一成“分数表 bundle”，以便外部验证代码对任意模型通用。
# ============================================================================

suppressPackageStartupMessages(library(splines))

ALL_COHORTS <- c("UKB", EXTERNAL_COHORTS)
ZOO_DIR <- file.path(OUTPUT_ROOT, "06_model_zoo")

make_score_bundle <- function(name, scores, ukb_df) {
  s <- scores$UKB
  s <- s$score[match(ukb_df$id, s$id)]
  if (any(!is.finite(s))) stop_bad("%s 的 UKB 分数缺失", name)
  cal <- coxph(Surv(ukb_df$diabetes_survival_time, ukb_df$diabetes_event) ~ s)
  b <- list(
    name = name, scores = scores,
    calib_dev = list(beta = as.numeric(coef(cal)[1]),
                     basehaz = basehaz(cal, centered = FALSE)[, c("time", "hazard")]),
    training_cindex = calc_cindex(ukb_df$diabetes_survival_time, ukb_df$diabetes_event, s)
  )
  class(b) <- c("t2d9_score_bundle", class(b))
  b
}

score_lookup <- function(bundle, df) {
  cohort <- attr(df, "cohort_name")
  if (is.null(cohort)) stop_bad("分数表 bundle 需要 attr(df, 'cohort_name')")
  tab <- bundle$scores[[cohort]]
  if (is.null(tab)) stop_bad("%s 没有队列 %s 的分数", bundle$name, cohort)
  s <- tab$score[match(as.character(df$id), as.character(tab$id))]
  if (any(!is.finite(s))) stop_bad("%s 在 %s 中有 %d 人缺分数", bundle$name, cohort, sum(!is.finite(s)))
  s
}

# 覆盖 01_model_core.R 中的 model_score，加入分数表类型
model_score <- function(bundle, df) {
  if (inherits(bundle, "t2d9_ensemble_bundle")) predict_ensemble_bundle(bundle, df)$score
  else if (inherits(bundle, "t2d9_simplecox_bundle")) predict_simple_cox_bundle(bundle, df)$score
  else if (inherits(bundle, "t2d9_score_bundle")) score_lookup(bundle, df)
  else stop_bad("未知 bundle 类型")
}

load_all_cohorts <- function() {
  out <- lapply(ALL_COHORTS, function(nm) {
    x <- readRDS(file.path(DIRS$cohorts, paste0(nm, ".rds")))
    attr(x$data, "cohort_name") <- nm
    x
  })
  setNames(out, ALL_COHORTS)
}

export_predictor_csvs <- function(cohorts, dir = file.path(ZOO_DIR, "predictor_csv")) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  for (nm in names(cohorts)) {
    d <- cohorts[[nm]]$data
    out <- data.frame(id = d$id, d[, PREDICTORS])
    if (nm == "UKB") { out$time <- d$diabetes_survival_time; out$event <- d$diabetes_event }
    write_csv(out, file.path(dir, paste0(nm, ".csv")))
  }
  invisible(dir)
}

# -------------------- 样条 + 两两交互 Cox（结点由 UKB 确定） ----------------

SPLINE_CONT <- c("age", MARKERS)

fit_spline_design <- function(train, df_spline = 3) {
  bases <- lapply(SPLINE_CONT, function(v) ns(train[[v]], df = df_spline))
  names(bases) <- SPLINE_CONT
  function(d) {
    sp <- do.call(cbind, lapply(SPLINE_CONT, function(v) {
      m <- predict(bases[[v]], d[[v]]); colnames(m) <- paste0(v, "_ns", seq_len(ncol(m))); m
    }))
    pairs <- combn(PREDICTORS, 2)
    int <- sapply(seq_len(ncol(pairs)), function(k) d[[pairs[1, k]]] * d[[pairs[2, k]]])
    colnames(int) <- paste(pairs[1, ], pairs[2, ], sep = "_x_")
    cbind(sex_numeric = d$sex_numeric, sp, int)
  }
}

build_spline_int_cox <- function(cohorts) {
  ukb <- cohorts$UKB$data
  make <- fit_spline_design(ukb)
  X <- make(ukb)
  fit <- coxph(Surv(ukb$diabetes_survival_time, ukb$diabetes_event) ~ X)
  beta <- coef(fit); beta[!is.finite(beta)] <- 0
  scores <- lapply(cohorts, function(x) data.frame(id = x$data$id, score = as.numeric(make(x$data) %*% beta)))
  b <- make_score_bundle("SplineIntCox", scores, ukb)
  b$coefficients <- beta
  b
}

# ------------------------------ XGBoost-Cox ---------------------------------

build_xgb_cox <- function(cohorts, params, nrounds, n_seeds = 5L) {
  suppressPackageStartupMessages(library(xgboost))
  ukb <- cohorts$UKB$data
  lab <- ifelse(ukb$diabetes_event == 1L, ukb$diabetes_survival_time, -ukb$diabetes_survival_time)
  d <- xgb.DMatrix(as.matrix(ukb[, PREDICTORS]), label = lab)
  models <- lapply(seq_len(n_seeds), function(s) {
    p <- params; p$seed <- SEED + s
    xgb.train(params = p, data = d, nrounds = nrounds, verbose = 0)
  })
  scores <- lapply(cohorts, function(x) {
    X <- as.matrix(x$data[, PREDICTORS])
    data.frame(id = x$data$id, score = rowMeans(sapply(models, function(m) predict(m, X, outputmargin = TRUE))))
  })
  b <- make_score_bundle("XGBoostCox", scores, ukb)
  b$params <- params; b$nrounds <- nrounds
  b
}

# ------------------------- Python 神经网络模型的分数 -------------------------

read_python_scores <- function(name, dir) {
  scores <- lapply(ALL_COHORTS, function(nm) {
    f <- file.path(dir, paste0(nm, "_scores.csv"))
    if (!file.exists(f)) stop_bad("缺少 %s", f)
    read_csv(f, show_col_types = FALSE, col_types = cols(id = col_character(), score = col_double()))
  })
  setNames(scores, ALL_COHORTS)
}

# ------------------------------ Super Learner --------------------------------
# 组合各模型的 5 年风险（每个模型用自己的 UKB 映射），权重来自模型比较中在 B 集
# 以 IPCW-Brier 学到的非负权重。
build_superlearner <- function(bundles, weights, cohorts) {
  weights <- weights[names(weights) %in% names(bundles) & weights > 1e-3]
  weights <- weights / sum(weights)
  scores <- lapply(names(cohorts), function(nm) {
    df <- cohorts[[nm]]$data
    r <- sapply(names(weights), function(m) {
      b <- bundles[[m]]
      risk_from_mapping(model_score(b, df), b$calib_dev$beta, b$calib_dev$basehaz, HORIZON_YEARS)
    })
    data.frame(id = df$id, score = qlogis(as.numeric(r %*% weights)))
  })
  names(scores) <- names(cohorts)
  b <- make_score_bundle("SuperLearner", scores, cohorts$UKB$data)
  b$weights <- weights
  b
}
