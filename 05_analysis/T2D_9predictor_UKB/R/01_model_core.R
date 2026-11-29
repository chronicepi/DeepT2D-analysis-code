suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
  library(MASS)
  library(dplyr)
  library(readr)
  library(tidyr)
})

stop_bad <- function(..., call. = FALSE) stop(sprintf(...), call. = call.)

assert_columns <- function(df, cols, label) {
  miss <- setdiff(cols, names(df))
  if (length(miss)) stop_bad("%s 缺少字段: %s", label, paste(miss, collapse = ", "))
  invisible(TRUE)
}

assert_unique_id <- function(df, id, label) {
  if (anyNA(df[[id]])) stop_bad("%s 的 %s 存在缺失", label, id)
  ndup <- sum(duplicated(df[[id]]))
  if (ndup > 0) stop_bad("%s 的 %s 不是一人一行（重复行=%d）", label, id, ndup)
  invisible(TRUE)
}

parse_date_flexible <- function(x) {
  if (inherits(x, "Date")) return(x)
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "N/A", ".")] <- NA_character_
  out <- suppressWarnings(as.Date(x, format = "%Y-%m-%d"))
  bad <- is.na(out) & !is.na(x)
  if (any(bad)) {
    for (fmt in c("%Y/%m/%d", "%Y%m%d", "%m/%d/%Y", "%d/%m/%Y")) {
      z <- suppressWarnings(as.Date(x[bad], format = fmt))
      out[which(bad)[!is.na(z)]] <- z[!is.na(z)]
      bad <- is.na(out) & !is.na(x)
      if (!any(bad)) break
    }
  }
  out
}

min_date_or_na <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) as.Date(NA) else min(x)
}

flag_yes <- function(x) {
  tolower(trimws(as.character(x))) %in% c("1", "yes", "y", "true", "t", "是")
}

# ------------------------------ 队列定稿 ------------------------------------

clean_common_values <- function(df) {
  num <- intersect(c("age", MARKERS), names(df))
  df[num] <- lapply(df[num], function(x) suppressWarnings(as.numeric(x)))
  if ("age" %in% names(df)) df$age[df$age < 18 | df$age > 110] <- NA_real_
  if ("BMI" %in% names(df)) df$BMI[df$BMI < 10 | df$BMI > 60] <- NA_real_
  if ("waist" %in% names(df)) df$waist[df$waist < 30 | df$waist > 200] <- NA_real_
  pos <- intersect(c("glycated_haemoglobin", "glucose", "hdl_cholesterol", "triglycerides", "wbc"), names(df))
  for (v in pos) df[[v]][!is.finite(df[[v]]) | df[[v]] <= 0] <- NA_real_
  df
}

# 单位错误（如 HbA1c 仍为 IFCC mmol/mol、血糖仍为 mg/dL）会让冻结模型完全失效；
# 用中位数的合理范围拦截。
UNIT_PLAUSIBLE_MEDIAN <- list(
  glycated_haemoglobin = c(4, 8), glucose = c(3, 10), hdl_cholesterol = c(0.5, 3),
  triglycerides = c(0.3, 5), wbc = c(2, 15), BMI = c(15, 40), waist = c(50, 130),
  age = c(18, 100)
)

check_unit_plausibility <- function(df, label) {
  for (v in names(UNIT_PLAUSIBLE_MEDIAN)) {
    m <- median(df[[v]], na.rm = TRUE)
    r <- UNIT_PLAUSIBLE_MEDIAN[[v]]
    if (!is.finite(m) || m < r[1] || m > r[2]) {
      stop_bad("%s 的 %s 中位数=%.3f 超出合理范围 [%g, %g]，请检查单位", label, v, m, r[1], r[2])
    }
  }
  if (!all(df$sex_numeric %in% c(0, 1))) stop_bad("%s 的 sex_numeric 必须为 0/1", label)
  invisible(TRUE)
}

# df 必须含 id、age、sex_numeric、MARKERS、diabetes_survival_time、diabetes_event；
# 可选 interval_L / interval_R（年；右删失者 interval_R = Inf），用于区间删失敏感性分析。
finalize_analysis_cohort <- function(df, cohort_name, horizon_years = HORIZON_YEARS,
                                     min_n = 200L, min_events = 50L) {
  assert_columns(df, c("id", "diabetes_survival_time", "diabetes_event", PREDICTORS), cohort_name)
  df <- clean_common_values(df)
  before_cc <- nrow(df)
  missing_by_var <- vapply(PREDICTORS, function(v) sum(!is.finite(df[[v]])), numeric(1))
  df <- df %>%
    filter(
      is.finite(age), sex_numeric %in% c(0, 1),
      is.finite(diabetes_survival_time), diabetes_survival_time > 0,
      diabetes_event %in% c(0L, 1L),
      if_all(all_of(MARKERS), ~ is.finite(.x))
    )
  df$diabetes_event <- as.integer(df$diabetes_event)
  df$id <- as.character(df$id)
  assert_unique_id(df, "id", paste0(cohort_name, " analysis cohort"))
  if (nrow(df) < min_n) stop_bad("%s 完整病例仅 %d 人", cohort_name, nrow(df))
  if (sum(df$diabetes_event) < min_events) stop_bad("%s 完整病例事件仅 %d 个", cohort_name, sum(df$diabetes_event))
  check_unit_plausibility(df, cohort_name)

  audit <- data.frame(
    cohort = cohort_name,
    before_complete_case = before_cc,
    analysis_n = nrow(df),
    events = sum(df$diabetes_event),
    event_percent = 100 * mean(df$diabetes_event),
    median_followup_years = median(df$diabetes_survival_time),
    max_followup_years = max(df$diabetes_survival_time),
    at_risk_beyond_horizon = sum(df$diabetes_survival_time >= horizon_years),
    events_by_horizon = sum(df$diabetes_event == 1 & df$diabetes_survival_time <= horizon_years),
    stringsAsFactors = FALSE
  )
  for (v in names(missing_by_var)) audit[[paste0("missing_", v)]] <- missing_by_var[[v]]
  list(data = df, audit = audit, name = cohort_name)
}

# 外部队列随访不足时下调评估时点
choose_eval_horizon <- function(time, event, target = HORIZON_YEARS,
                                min_at_risk = MIN_AT_RISK_AT_HORIZON,
                                min_at_risk_frac = MIN_AT_RISK_FRACTION,
                                min_events = MIN_EVENTS_BY_HORIZON) {
  need <- max(min_at_risk, ceiling(min_at_risk_frac * length(time)))
  for (h in seq(target, 1, by = -0.5)) {
    if (sum(time >= h) >= need && sum(event == 1L & time <= h) >= min_events) return(h)
  }
  stop_bad("随访不足以在任何 ≥1 年的时点评估")
}

# ------------------------------ 特征工程 ------------------------------------
# 所有需要学习的量（winsor 界值、中心/尺度、RCS 结点）都只在训练数据上估计。

winsor_limits <- function(x, p) {
  as.numeric(quantile(x, probs = c(p, 1 - p), na.rm = TRUE, names = FALSE, type = 8))
}

apply_winsor <- function(x, lim) pmin(pmax(x, lim[1]), lim[2])

fit_robust_preprocess <- function(df, vars, winsor_p) {
  params <- setNames(vector("list", length(vars)), vars)
  out <- df
  for (v in vars) {
    x <- as.numeric(out[[v]])
    lim <- winsor_limits(x, winsor_p)
    xw <- apply_winsor(x, lim)
    center <- median(xw, na.rm = TRUE)
    scale <- mad(xw, na.rm = TRUE, constant = 1.4826)
    if (!is.finite(scale) || scale < 1e-10) scale <- 1
    out[[v]] <- (xw - center) / scale
    params[[v]] <- list(wins_limits = lim, center = center, scale = scale)
  }
  list(data = out, params = params)
}

apply_robust_preprocess <- function(df, params) {
  out <- df
  miss <- setdiff(names(params), names(out))
  if (length(miss)) stop_bad("验证数据缺少预处理变量: %s", paste(miss, collapse = ", "))
  for (v in names(params)) {
    p <- params[[v]]
    out[[v]] <- (apply_winsor(as.numeric(out[[v]]), p$wins_limits) - p$center) / p$scale
  }
  out
}

add_composites_raw <- function(df) {
  out <- df
  out$TyG_raw <- log((out$triglycerides * out$glucose) / 2)
  out$AIP_raw <- log10(out$triglycerides / out$hdl_cholesterol)
  out$TyG_raw[!is.finite(out$TyG_raw)] <- NA_real_
  out$AIP_raw[!is.finite(out$AIP_raw)] <- NA_real_
  out
}

rcs_basis <- function(x, knots, basis_sds = NULL) {
  knots <- as.numeric(knots)
  if (length(knots) < 3 || any(!is.finite(knots)) || any(diff(knots) <= 0)) {
    stop_bad("RCS knots 无效: %s", paste(knots, collapse = ","))
  }
  k <- length(knots)
  ref <- knots[k]
  ref1 <- knots[k - 1]
  mat <- matrix(0, nrow = length(x), ncol = k - 2)
  for (j in seq_len(k - 2)) {
    mat[, j] <- pmax(x - knots[j], 0)^3 -
      pmax(x - ref1, 0)^3 * (ref - knots[j]) / (ref - ref1) +
      pmax(x - ref, 0)^3 * (ref1 - knots[j]) / (ref - ref1)
  }
  if (is.null(basis_sds)) basis_sds <- apply(mat, 2, sd, na.rm = TRUE)
  basis_sds[!is.finite(basis_sds) | basis_sds < 1e-10] <- 1
  list(matrix = sweep(mat, 2, basis_sds, "/"), sds = basis_sds)
}

fit_add_rcs <- function(df, variables, n_knots = RCS_KNOTS) {
  probs <- switch(
    as.character(n_knots),
    "3" = c(.10, .50, .90),
    "4" = c(.05, .35, .65, .95),
    "5" = c(.05, .275, .50, .725, .95),
    stop_bad("RCS_KNOTS 仅支持 3/4/5")
  )
  out <- df
  knots <- list()
  sds <- list()
  for (v in variables) {
    kv <- as.numeric(quantile(out[[v]], probs = probs, na.rm = TRUE, names = FALSE, type = 8))
    if (length(unique(kv)) != length(kv)) stop_bad("%s 的 RCS knots 重合", v)
    b <- rcs_basis(out[[v]], kv)
    colnames(b$matrix) <- paste0(v, "_rcs", seq_len(ncol(b$matrix)))
    out <- bind_cols(out, as.data.frame(b$matrix))
    knots[[v]] <- kv
    sds[[v]] <- b$sds
  }
  list(data = out, knots = knots, sds = sds)
}

apply_add_rcs <- function(df, knots, sds) {
  out <- df
  for (v in names(knots)) {
    b <- rcs_basis(out[[v]], knots[[v]], sds[[v]])
    colnames(b$matrix) <- paste0(v, "_rcs", seq_len(ncol(b$matrix)))
    out <- bind_cols(out, as.data.frame(b$matrix))
  }
  out
}

add_interactions <- function(df, interactions = INTERACTIONS) {
  out <- df
  for (z in interactions) out[[paste0(z[1], "_x_", z[2])]] <- out[[z[1]]] * out[[z[2]]]
  out
}

fit_feature_recipe <- function(df, winsor_p, rcs_knots = RCS_KNOTS) {
  out <- add_composites_raw(df[, PREDICTORS, drop = FALSE])
  pp <- fit_robust_preprocess(out, c(MARKERS, "TyG_raw", "AIP_raw"), winsor_p)
  out <- pp$data
  names(out)[names(out) == "TyG_raw"] <- "TyG_index"
  names(out)[names(out) == "AIP_raw"] <- "AIP_index"
  rr <- fit_add_rcs(out, RCS_VARIABLES, rcs_knots)
  out <- add_interactions(rr$data)
  list(
    data = out,
    recipe = list(
      winsor_p = winsor_p, preprocess = pp$params,
      rcs_knots = rr$knots, rcs_sds = rr$sds, interactions = INTERACTIONS
    )
  )
}

apply_feature_recipe <- function(df, recipe) {
  out <- add_composites_raw(df[, PREDICTORS, drop = FALSE])
  out <- apply_robust_preprocess(out, recipe$preprocess)
  names(out)[names(out) == "TyG_raw"] <- "TyG_index"
  names(out)[names(out) == "AIP_raw"] <- "AIP_index"
  out <- apply_add_rcs(out, recipe$rcs_knots, recipe$rcs_sds)
  add_interactions(out, recipe$interactions)
}

candidate_features <- function(df) {
  cand <- unique(c(
    PREDICTORS, "TyG_index", "AIP_index",
    grep("_rcs[0-9]+$", names(df), value = TRUE),
    grep("_x_", names(df), value = TRUE)
  ))
  cand <- intersect(cand, names(df))
  ok <- vapply(cand, function(v) {
    x <- df[[v]]
    all(is.finite(x)) && length(unique(x)) >= 2 && var(x) > 1e-8
  }, logical(1))
  cand[ok]
}

# ------------------------------ 划分与折 ------------------------------------

make_stratified_split <- function(event, train_frac = .7, seed = 1) {
  set.seed(seed)
  ev <- sample(which(event == 1L))
  ne <- sample(which(event == 0L))
  tr <- sort(c(ev[seq_len(max(1, floor(length(ev) * train_frac)))],
               ne[seq_len(max(1, floor(length(ne) * train_frac)))]))
  list(train = tr, test = setdiff(seq_along(event), tr))
}

make_stratified_folds <- function(event, k, seed) {
  set.seed(seed)
  fold_id <- integer(length(event))
  for (level in c(0L, 1L)) {
    idx <- sample(which(event == level))
    fold_id[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  lapply(seq_len(k), function(i) which(fold_id == i))
}

# bootstrap 样本中同一人的副本必须落在同一折
make_grouped_stratified_folds <- function(event, group, k, seed) {
  event <- as.integer(event)
  group <- as.character(group)
  group_event <- tapply(event, group, function(x) x[1])
  groups <- names(group_event)
  group_weight <- table(group)
  assigned <- setNames(integer(length(groups)), groups)
  set.seed(seed)
  for (level in c(0L, 1L)) {
    gl <- sample(groups[group_event == level])
    if (length(gl) < k) stop_bad("分组交叉验证中结局=%d的独立研究对象少于fold数", level)
    gl <- gl[order(as.numeric(group_weight[gl]), decreasing = TRUE)]
    load <- numeric(k)
    for (g in gl) {
      ff <- which.min(load)
      assigned[g] <- ff
      load[ff] <- load[ff] + as.numeric(group_weight[g])
    }
  }
  row_fold <- unname(assigned[group])
  lapply(seq_len(k), function(i) which(row_fold == i))
}

calc_cindex <- function(time, event, score) {
  ok <- is.finite(time) & is.finite(event) & is.finite(score)
  if (sum(ok) < 20 || sum(event[ok] == 1L) < 3) return(NA_real_)
  as.numeric(concordance(Surv(time[ok], event[ok]) ~ I(-score[ok]))$concordance)
}

# ------------------------------ 调参 ----------------------------------------

# glmnet 5.x 新增 cox.ties 且弃用 maxit 参数；固定为 4.x 的 Breslow 以与原结果可比
GLMNET_HAS_COX_TIES <- "cox.ties" %in% names(formals(glmnet::glmnet))
glmnet_cox <- function(x, y, ...) {
  if (GLMNET_HAS_COX_TIES) {
    glmnet(x, y, family = "cox", standardize = TRUE, cox.ties = "breslow",
           control = list(maxit = 100000), ...)
  } else {
    glmnet(x, y, family = "cox", standardize = TRUE, maxit = 100000, ...)
  }
}

make_lambda_grid <- function(df, winsor_p, alpha, nlambda = NLAMBDA, rcs_knots = RCS_KNOTS) {
  eng <- fit_feature_recipe(df, winsor_p, rcs_knots)
  feats <- candidate_features(eng$data)
  fit <- glmnet_cox(
    as.matrix(eng$data[, feats, drop = FALSE]),
    Surv(df$diabetes_survival_time, df$diabetes_event),
    alpha = alpha, nlambda = max(nlambda, 50)
  )
  lg <- sort(unique(fit$lambda[is.finite(fit$lambda) & fit$lambda >= 1e-6 & fit$lambda <= 10]),
             decreasing = TRUE)
  if (length(lg) < 5) stop_bad("alpha=%.2f 的有效 lambda 少于 5 个", alpha)
  if (length(lg) > nlambda) lg <- lg[unique(round(seq(1, length(lg), length.out = nlambda)))]
  lg
}

tune_model_grid <- function(df, winsor_grid = WINSOR_GRID, alpha_grid = ALPHA_GRID,
                            n_folds = N_FOLDS, cv_repeats = N_CV_REPEATS,
                            nlambda = NLAMBDA, seed = SEED, rcs_knots = RCS_KNOTS,
                            fold_group = NULL, workers = 1L) {
  # 所有组合共用同一套折，保证组合之间可比
  fold_sets <- lapply(seq_len(cv_repeats), function(rr) {
    if (is.null(fold_group)) make_stratified_folds(df$diabetes_event, n_folds, seed + rr * 1009)
    else make_grouped_stratified_folds(df$diabetes_event, fold_group, n_folds, seed + rr * 1009)
  })
  combos <- expand.grid(wp = winsor_grid, alpha = alpha_grid)
  tune_one <- function(k) {
    wp <- combos$wp[k]; alpha <- combos$alpha[k]
    lambda_grid <- make_lambda_grid(df, wp, alpha, nlambda, rcs_knots)
    score_sum <- numeric(length(lambda_grid))
    score_n <- integer(length(lambda_grid))
    for (folds in fold_sets) {
      for (va_idx in folds) {
        tr <- df[-va_idx, , drop = FALSE]
        va <- df[va_idx, , drop = FALSE]
        if (sum(tr$diabetes_event) < 20 || sum(va$diabetes_event) < 3) next
        eng_tr <- fit_feature_recipe(tr, wp, rcs_knots)
        feats <- candidate_features(eng_tr$data)
        eng_va <- apply_feature_recipe(va, eng_tr$recipe)
        fit <- tryCatch(glmnet_cox(
          as.matrix(eng_tr$data[, feats, drop = FALSE]),
          Surv(tr$diabetes_survival_time, tr$diabetes_event),
          alpha = alpha, lambda = lambda_grid
        ), error = function(e) NULL)
        if (is.null(fit)) next
        pred <- tryCatch(
          suppressWarnings(predict(fit, as.matrix(eng_va[, feats, drop = FALSE]), s = lambda_grid, type = "link")),
          error = function(e) NULL
        )
        if (is.null(pred)) next
        if (is.vector(pred)) pred <- matrix(pred, ncol = 1)
        for (j in seq_along(lambda_grid)) {
          if (j > ncol(pred) || sd(pred[, j]) < 1e-8) next
          ci <- calc_cindex(va$diabetes_survival_time, va$diabetes_event, pred[, j])
          if (is.finite(ci)) {
            score_sum[j] <- score_sum[j] + ci
            score_n[j] <- score_n[j] + 1L
          }
        }
      }
    }
    min_valid <- ceiling(n_folds * cv_repeats * .60)
    mean_score <- ifelse(score_n >= min_valid, score_sum / score_n, NA_real_)
    if (all(!is.finite(mean_score))) return(NULL)
    best <- which.max(mean_score)
    data.frame(winsor_p = wp, alpha = alpha, lambda = lambda_grid[best],
               cv_cindex = mean_score[best], valid_folds = score_n[best])
  }
  results <- par_lapply(seq_len(nrow(combos)), tune_one, workers = workers)
  results <- results[!vapply(results, is.null, logical(1))]
  if (!length(results)) stop_bad("全部调参组合失败")
  grid <- bind_rows(results)
  best_en <- grid %>% arrange(desc(cv_cindex), desc(valid_folds), alpha) %>% slice(1)
  wp <- best_en$winsor_p[[1]]
  best_ridge <- grid %>% filter(winsor_p == wp, alpha == 0) %>% arrange(desc(cv_cindex)) %>% slice(1)
  best_lasso <- grid %>% filter(winsor_p == wp, alpha == 1) %>% arrange(desc(cv_cindex)) %>% slice(1)
  if (!nrow(best_ridge) || !nrow(best_lasso)) stop_bad("最佳 winsor 下 Ridge/Lasso 调参缺失")
  list(
    grid = grid,
    selected = list(
      winsor_p = wp,
      en_alpha = best_en$alpha[[1]], en_lambda = best_en$lambda[[1]],
      ridge_lambda = best_ridge$lambda[[1]], lasso_lambda = best_lasso$lambda[[1]],
      en_cv_cindex = best_en$cv_cindex[[1]],
      ridge_cv_cindex = best_ridge$cv_cindex[[1]],
      lasso_cv_cindex = best_lasso$cv_cindex[[1]]
    )
  )
}

# glmnet 路径中偶有重复 lambda，predict 内部插值会发出无害的 "collapsing to unique 'x'" 警告
glmnet_link <- function(fit, x, s) {
  suppressWarnings(as.numeric(predict(fit, x, s = s, type = "link")))
}

fit_glmnet_safe <- function(x, y, alpha, lambda_target, label) {
  path0 <- glmnet_cox(x, y, alpha = alpha, nlambda = 100)
  lg <- sort(unique(c(path0$lambda, lambda_target)), decreasing = TRUE)
  lg <- lg[is.finite(lg) & lg >= 1e-6 & lg <= 10]
  fit <- glmnet_cox(x, y, alpha = alpha, lambda = lg)
  # 优先使用调参值；若退化，只向更小惩罚移动
  for (lam in unique(c(lambda_target, sort(lg[lg < lambda_target], decreasing = TRUE)))) {
    lp <- tryCatch(glmnet_link(fit, x, lam), error = function(e) NULL)
    cf <- tryCatch(suppressWarnings(as.numeric(coef(fit, s = lam))), error = function(e) NULL)
    if (!is.null(lp) && !is.null(cf) && all(is.finite(lp)) && sd(lp) >= 1e-8 && sum(abs(cf) > 1e-10) >= 1) {
      return(list(fit = fit, lambda = lam, lp = lp, nz = sum(abs(cf) > 1e-10)))
    }
  }
  stop_bad("%s 在目标 lambda 及更小惩罚下均退化", label)
}

# 瘦身 coxph：去掉与样本量同长度的向量，保留预测所需部分
slim_coxph <- function(fit) {
  for (nm in c("linear.predictors", "residuals", "y", "x", "model", "weights", "na.action")) fit[[nm]] <- NULL
  fit
}

ecdf_map <- function(x, reference_sorted) {
  findInterval(as.numeric(x), reference_sorted) / (length(reference_sorted) + 1)
}

# ------------------------------ Ensemble ------------------------------------

fit_ensemble_bundle <- function(df, tuning, cohort_name, rcs_knots = RCS_KNOTS,
                                ecdf_reference_max = 50000L) {
  hp <- tuning$selected
  eng <- fit_feature_recipe(df, hp$winsor_p, rcs_knots)
  pdat <- eng$data
  feats <- candidate_features(pdat)
  x <- as.matrix(pdat[, feats, drop = FALSE])
  y <- Surv(df$diabetes_survival_time, df$diabetes_event)
  pdat$diabetes_survival_time <- df$diabetes_survival_time
  pdat$diabetes_event <- df$diabetes_event

  en <- fit_glmnet_safe(x, y, hp$en_alpha, hp$en_lambda, "ElasticNet")
  ridge <- fit_glmnet_safe(x, y, 0, hp$ridge_lambda, "Ridge")
  lasso <- fit_glmnet_safe(x, y, 1, hp$lasso_lambda, "Lasso")

  n_events <- sum(df$diabetes_event)
  if (n_events < 10 * length(feats)) {
    stop_bad("非惩罚 Cox 的 EPV<10（events=%d, features=%d）", n_events, length(feats))
  }
  form_full <- as.formula(paste("Surv(diabetes_survival_time, diabetes_event) ~", paste(feats, collapse = " + ")))
  cox <- coxph(form_full, data = pdat, x = FALSE, y = FALSE, model = FALSE)
  lp_cox <- as.numeric(predict(cox, newdata = pdat, type = "lp"))
  if (!all(is.finite(lp_cox)) || sd(lp_cox) < 1e-8) stop_bad("非惩罚 Cox 退化")

  null_fit <- coxph(Surv(diabetes_survival_time, diabetes_event) ~ 1, data = pdat)
  step <- suppressWarnings(MASS::stepAIC(
    null_fit,
    scope = list(lower = ~1, upper = as.formula(paste("~", paste(feats, collapse = " + ")))),
    direction = "both", k = 2, trace = 0
  ))
  if (!length(coef(step))) stop_bad("Step Cox 未选中任何变量")
  lp_step <- as.numeric(predict(step, newdata = pdat, type = "lp"))
  if (!all(is.finite(lp_step)) || sd(lp_step) < 1e-8) stop_bad("Step Cox 退化")

  lp_dev <- list(EN = en$lp, Ridge = ridge$lp, Lasso = lasso$lp, Cox = lp_cox, Step = lp_step)
  # ECDF 参考分布：大样本时用等距分位数压缩（结果与完整排序几乎相同）
  refs <- lapply(lp_dev, function(z) {
    z <- sort(z)
    if (length(z) > ecdf_reference_max) {
      z <- as.numeric(quantile(z, probs = seq(0, 1, length.out = ecdf_reference_max), names = FALSE, type = 1))
    }
    z
  })
  u <- do.call(cbind, Map(ecdf_map, lp_dev, refs))
  score <- rowMeans(u)
  calib <- coxph(Surv(df$diabetes_survival_time, df$diabetes_event) ~ score)

  bundle <- list(
    schema_version = "UKB_T2D_9predictor_ensemble_v1",
    developed_in = cohort_name,
    created_at = Sys.time(),
    predictors = PREDICTORS,
    markers = MARKERS,
    unit_schema = UNITS,
    feature_recipe = eng$recipe,
    final_features = feats,
    fits = list(EN = en$fit, Ridge = ridge$fit, Lasso = lasso$fit,
                Cox = slim_coxph(cox), Step = slim_coxph(step)),
    glmnet_params = list(
      en_alpha = hp$en_alpha, en_lambda_target = hp$en_lambda, en_lambda = en$lambda,
      ridge_lambda_target = hp$ridge_lambda, ridge_lambda = ridge$lambda,
      lasso_lambda_target = hp$lasso_lambda, lasso_lambda = lasso$lambda
    ),
    ecdf_reference = refs,
    calib_dev = list(
      beta = as.numeric(coef(calib)[1]),
      basehaz = basehaz(calib, centered = FALSE)[, c("time", "hazard")],
      n = nrow(df), events = n_events
    ),
    diagnostics = list(
      tuning = tuning, n = nrow(df), events = n_events,
      glmnet_nonzero = c(EN = en$nz, Ridge = ridge$nz, Lasso = lasso$nz),
      step_selected = names(coef(step)),
      training_cindex = calc_cindex(df$diabetes_survival_time, df$diabetes_event, score)
    )
  )
  class(bundle) <- c("t2d9_ensemble_bundle", class(bundle))
  bundle
}

predict_ensemble_bundle <- function(bundle, df) {
  if (!inherits(bundle, "t2d9_ensemble_bundle")) stop_bad("bundle 类型不正确")
  assert_columns(df, bundle$predictors, "prediction data")
  pdat <- apply_feature_recipe(df, bundle$feature_recipe)
  x <- as.matrix(pdat[, bundle$final_features, drop = FALSE])
  gp <- bundle$glmnet_params
  lp <- list(
    EN = glmnet_link(bundle$fits$EN, x, gp$en_lambda),
    Ridge = glmnet_link(bundle$fits$Ridge, x, gp$ridge_lambda),
    Lasso = glmnet_link(bundle$fits$Lasso, x, gp$lasso_lambda),
    Cox = as.numeric(predict(bundle$fits$Cox, newdata = pdat, type = "lp")),
    Step = as.numeric(predict(bundle$fits$Step, newdata = pdat, type = "lp"))
  )
  if (any(!vapply(lp, function(x) all(is.finite(x)), logical(1)))) stop_bad("预测出现非有限值")
  u <- do.call(cbind, Map(ecdf_map, lp, bundle$ecdf_reference))
  colnames(u) <- names(lp)
  list(score = rowMeans(u), base_lp = lp, mapped_scores = u)
}

# ------------------------------ Simple Cox ----------------------------------

SIMPLE_FORMULA <- as.formula(paste(
  "Surv(diabetes_survival_time, diabetes_event) ~", paste(PREDICTORS, collapse = " + ")
))

fit_simple_cox_bundle <- function(df, cohort_name) {
  fit <- coxph(SIMPLE_FORMULA, data = df, ties = "efron", x = FALSE, y = FALSE, model = FALSE)
  score <- as.numeric(predict(fit, newdata = df, type = "lp"))
  if (any(!is.finite(score)) || sd(score) < 1e-10) stop_bad("Simple Cox 开发分数无效")
  map_fit <- coxph(Surv(df$diabetes_survival_time, df$diabetes_event) ~ score, ties = "efron")
  bundle <- list(
    schema_version = "UKB_T2D_9predictor_simplecox_v1",
    developed_in = cohort_name,
    created_at = Sys.time(),
    predictors = PREDICTORS,
    unit_schema = UNITS,
    fit = slim_coxph(fit),
    coefficients = coef(fit),
    calib_dev = list(
      beta = as.numeric(coef(map_fit)[1]),
      basehaz = basehaz(map_fit, centered = FALSE)[, c("time", "hazard")],
      n = nrow(df), events = sum(df$diabetes_event)
    ),
    diagnostics = list(
      n = nrow(df), events = sum(df$diabetes_event),
      training_cindex = calc_cindex(df$diabetes_survival_time, df$diabetes_event, score),
      coef_table = as.data.frame(summary(fit)$coefficients)
    )
  )
  class(bundle) <- c("t2d9_simplecox_bundle", class(bundle))
  bundle
}

predict_simple_cox_bundle <- function(bundle, df) {
  if (!inherits(bundle, "t2d9_simplecox_bundle")) stop_bad("Simple Cox bundle 类型不正确")
  assert_columns(df, bundle$predictors, "prediction data")
  score <- as.numeric(predict(bundle$fit, newdata = df[, bundle$predictors, drop = FALSE], type = "lp"))
  if (any(!is.finite(score))) stop_bad("Simple Cox 预测出现非有限值")
  list(score = score)
}

# 两种模型统一接口：返回预后分数（越大风险越高）
model_score <- function(bundle, df) {
  if (inherits(bundle, "t2d9_ensemble_bundle")) predict_ensemble_bundle(bundle, df)$score
  else if (inherits(bundle, "t2d9_simplecox_bundle")) predict_simple_cox_bundle(bundle, df)$score
  else stop_bad("未知 bundle 类型")
}

# ------------------------------ 风险映射 ------------------------------------

basehaz_at <- function(basehaz_df, t0) {
  ok <- which(basehaz_df$time <= t0)
  if (!length(ok)) 0 else basehaz_df$hazard[max(ok)]
}

risk_from_mapping <- function(score, beta, basehaz_df, t0) {
  p <- 1 - exp(-basehaz_at(basehaz_df, t0) * exp(beta * score))
  pmin(pmax(p, 1e-8), 1 - 1e-8)
}

# 外部数据的两种重校准：B 只更新基线风险；C 同时更新斜率与基线风险
fit_recalibration_mappings <- function(time, event, score, beta_frozen) {
  dat <- data.frame(time = as.numeric(time), event = as.integer(event), score = as.numeric(score))
  dat$lp_frozen <- beta_frozen * dat$score
  base_fit <- tryCatch(coxph(Surv(time, event) ~ offset(lp_frozen), data = dat, ties = "efron"),
                       error = function(e) NULL)
  full_fit <- tryCatch(coxph(Surv(time, event) ~ score, data = dat, ties = "efron"),
                       error = function(e) NULL)
  if (is.null(base_fit) || is.null(full_fit)) stop_bad("外部重校准模型拟合失败")
  # basehaz() 总会对 offset 重新中心化；在明确参考 LP 处取曲线后换算为 H0(t)
  lp_ref <- mean(dat$lp_frozen)
  bh <- basehaz(base_fit, newdata = data.frame(lp_frozen = lp_ref))[, c("time", "hazard")]
  bh$hazard <- bh$hazard * exp(-lp_ref)
  fh <- basehaz(full_fit, newdata = data.frame(score = 0))[, c("time", "hazard")]
  list(
    baseline = list(beta = beta_frozen, basehaz = bh),
    full = list(beta = as.numeric(coef(full_fit)[1]), basehaz = fh)
  )
}

# ------------------------------ 右删失性能指标 ------------------------------

fit_censor_km <- function(time, event) survfit(Surv(time, 1L - event) ~ 1)

surv_at <- function(fit, times, left_limit = FALSE) {
  query <- pmax(as.numeric(times) - if (left_limit) 1e-10 else 0, 0)
  idx <- findInterval(query, fit$time)
  ans <- rep(1, length(query))
  ans[idx > 0L] <- fit$surv[idx[idx > 0L]]
  ans[!is.finite(ans)] <- 1
  pmax(ans, 1e-6)
}

ipcw_binary_data <- function(time, event, t0, km_cens = NULL) {
  if (is.null(km_cens)) km_cens <- fit_censor_km(time, event)
  case <- event == 1L & time <= t0
  control <- time > t0
  w <- numeric(length(time))
  if (any(case)) w[case] <- 1 / surv_at(km_cens, time[case], left_limit = TRUE)
  if (any(control)) w[control] <- 1 / surv_at(km_cens, rep(t0, sum(control)))
  list(y = as.integer(case), w = w, keep = w > 0 & is.finite(w))
}

calibration_ipcw <- function(time, event, risk, t0, km_cens = NULL) {
  z <- ipcw_binary_data(time, event, t0, km_cens)
  q <- qlogis(pmin(pmax(risk, 1e-6), 1 - 1e-6))
  keep <- z$keep & is.finite(q)
  calibration_logistic(z$y[keep], z$w[keep], q[keep])
}

# CIL：以 logit(预测风险) 为 offset 的截距；斜率：logit(预测风险) 的系数
calibration_logistic <- function(y, w, q) {
  if (length(y) < 30 || length(unique(y[w > 0])) < 2) return(c(CIL = NA_real_, Slope = NA_real_))
  f_cil <- tryCatch(suppressWarnings(glm(y ~ offset(q), family = binomial(), weights = w)), error = function(e) NULL)
  f_slope <- tryCatch(suppressWarnings(glm(y ~ q, family = binomial(), weights = w)), error = function(e) NULL)
  c(
    CIL = if (is.null(f_cil)) NA_real_ else unname(coef(f_cil)[1]),
    Slope = if (is.null(f_slope)) NA_real_ else unname(coef(f_slope)[2])
  )
}

brier_ipcw <- function(time, event, risk, t0, km_cens = NULL) {
  z <- ipcw_binary_data(time, event, t0, km_cens)
  if (!any(z$keep)) return(NA_real_)
  sum(z$w[z$keep] * (z$y[z$keep] - risk[z$keep])^2) / length(time)
}

# 与 timeROC 相同的累积/动态 IPCW AUC；按加权秩实现，O(n log n)
weighted_auc <- function(score, case_w, control_w) {
  ord <- order(score)
  s <- score[ord]; cw <- case_w[ord]; kw <- control_w[ord]
  grp <- rep.int(seq_along(rle(s)$lengths), rle(s)$lengths)
  kw_g <- as.numeric(rowsum(kw, grp, reorder = FALSE))
  cw_g <- as.numeric(rowsum(cw, grp, reorder = FALSE))
  below <- c(0, head(cumsum(kw_g), -1))
  num <- sum(cw_g * (below + 0.5 * kw_g))
  den <- sum(cw_g) * sum(kw_g)
  if (!is.finite(den) || den <= 0) return(NA_real_)
  num / den
}

auc_time_t0 <- function(time, event, score, t0) {
  z <- ipcw_binary_data(time, event, t0)
  keep <- z$keep & is.finite(score)
  if (!any(z$y[keep] == 1) || !any(z$y[keep] == 0)) return(NA_real_)
  weighted_auc(score[keep], z$w[keep] * (z$y[keep] == 1), z$w[keep] * (z$y[keep] == 0))
}

ibs_ipcw <- function(time, event, score, beta, basehaz_df, t0, km_cens = NULL) {
  if (t0 <= .25) return(NA_real_)
  grid <- seq(.25, t0, length.out = 40)
  vals <- vapply(grid, function(tt) {
    brier_ipcw(time, event, risk_from_mapping(score, beta, basehaz_df, tt), tt, km_cens)
  }, numeric(1))
  ok <- is.finite(vals)
  if (sum(ok) < 3) return(NA_real_)
  x <- grid[ok]; y <- vals[ok]
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2) / max(x)
}

global_calibration_slope <- function(time, event, lp) {
  fit <- tryCatch(coxph(Surv(time, event) ~ lp), error = function(e) NULL)
  if (is.null(fit)) NA_real_ else as.numeric(coef(fit)[1])
}

km_risk <- function(time, event, t0) {
  fit <- tryCatch(survfit(Surv(time, event) ~ 1), error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  1 - surv_at(fit, t0)
}

calibration_curve <- function(time, event, risk, t0, method, bins = 10) {
  br <- unique(quantile(risk, probs = seq(0, 1, length.out = bins + 1), na.rm = TRUE, names = FALSE))
  if (length(br) < 3) return(NULL)
  g <- cut(risk, breaks = br, include.lowest = TRUE, labels = FALSE)
  bind_rows(lapply(sort(unique(g)), function(i) {
    idx <- which(g == i)
    data.frame(Method = method, Bin = i, N = length(idx),
               Mean_Predicted = mean(risk[idx]),
               Observed = km_risk(time[idx], event[idx], t0))
  }))
}

metric_row <- function(time, event, score, risk, beta, basehaz_df, t0, method,
                       auc_t0 = NULL, include_ibs = TRUE) {
  km_cens <- fit_censor_km(time, event)
  cal <- calibration_ipcw(time, event, risk, t0, km_cens)
  obs <- km_risk(time, event, t0)
  data.frame(
    Method = method,
    Horizon_years = t0,
    C_index = calc_cindex(time, event, score),
    AUC_t0 = if (is.null(auc_t0)) auc_time_t0(time, event, score, t0) else auc_t0,
    CIL_t0 = cal[["CIL"]],
    Calibration_slope_t0 = cal[["Slope"]],
    Global_calibration_slope = global_calibration_slope(time, event, beta * score),
    Brier_t0 = brier_ipcw(time, event, risk, t0, km_cens),
    IBS_0_t0 = if (include_ibs) ibs_ipcw(time, event, score, beta, basehaz_df, t0, km_cens) else NA_real_,
    Mean_predicted_risk = mean(risk),
    Observed_risk_KM = obs,
    OE_ratio = obs / mean(risk),
    stringsAsFactors = FALSE
  )
}

metric_vector_from_row <- function(x) {
  keep <- setdiff(names(x), "Method")
  setNames(as.numeric(unlist(x[1, keep, drop = FALSE])), keep)
}

evaluate_bundle <- function(bundle, df, t0, method, include_ibs = TRUE) {
  score <- model_score(bundle, df)
  risk <- risk_from_mapping(score, bundle$calib_dev$beta, bundle$calib_dev$basehaz, t0)
  metric_row(df$diabetes_survival_time, df$diabetes_event, score, risk,
             bundle$calib_dev$beta, bundle$calib_dev$basehaz, t0, method,
             include_ibs = include_ibs)
}

summarise_draws <- function(draws, id_cols) {
  metric_cols <- setdiff(names(draws)[vapply(draws, is.numeric, logical(1))], id_cols)
  bind_rows(lapply(metric_cols, function(v) {
    x <- draws[[v]][is.finite(draws[[v]])]
    data.frame(
      Metric = v, N_valid = length(x),
      Mean = if (length(x)) mean(x) else NA_real_,
      SD = if (length(x) > 1) sd(x) else NA_real_,
      Q025 = if (length(x)) quantile(x, .025, names = FALSE) else NA_real_,
      Q975 = if (length(x)) quantile(x, .975, names = FALSE) else NA_real_
    )
  }))
}

# 带并行的 lapply；workers=1 时顺序运行
par_lapply <- function(X, FUN, workers = WORKERS, packages = c("survival", "glmnet", "MASS", "dplyr"),
                       globals = TRUE) {
  if (workers > 1L && length(X) > 1L &&
      requireNamespace("future", quietly = TRUE) && requireNamespace("future.apply", quietly = TRUE)) {
    old <- future::plan(future::multisession, workers = min(workers, length(X)))
    on.exit(future::plan(old), add = TRUE)
    future.apply::future_lapply(X, FUN, future.seed = TRUE, future.packages = packages,
                                future.globals = globals)
  } else {
    lapply(X, FUN)
  }
}
