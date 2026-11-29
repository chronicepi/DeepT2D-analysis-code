# ============================================================================
# 跨人群迁移：冻结 UKB 模型之外，用目标队列部分结局数据更新模型的各种策略，
# 在每个外部队列内做分层 K 折交叉拟合：K−1 折为“目标训练集”D(0)（有结局），
# 留出折为评估集。部署人群 D(d) 取目标训练集的协变量（与评估折同源、不含评估折，
# 无信息泄漏），因此目标数据自身的密度比 ω0≡1，只有 UKB（外部源 D(1)）需要加权。
#
#   S0_Frozen          UKB Simple Cox 原样使用
#   S1_Recal_baseline  UKB 线性预测值作 offset，在目标训练集重估基线风险
#   S2_Recal_slope     Cox(UKB 线性预测值)：重估斜率和基线风险
#   S3_Cox_target      论文 Cox-t：只用目标训练集的弹性网 Cox
#   S4_CoxTL_naive     论文 CoxTL-naive：两步迁移，不做协变量偏移校正
#   S5_CoxRTL          论文 CoxRTL：可迁移性筛选 + 密度比加权 + 两步迁移去偏
# 另外对灵活模型（如 DeepSurv）做 S1/S2 重校准，作为“复杂模型 + 最小更新”的对照；
#   S6_Debias_<模型>   以灵活模型的 UKB 分数为 offset，套用 CoxRTL 第二步（目标数据弹性网校正 δ，λ 按 C-index 取 lambda.min）。
#   S7_SlopeDebias_<模型> 分数斜率（不惩罚）与 9 变量校正 δ（弹性网）同时估计。
# ============================================================================

EN_ALPHA_TRANSFER <- 0.5

cox_basehaz_offset <- function(time, event, lp) {
  fit <- coxph(Surv(time, event) ~ offset(lp))
  ref <- mean(lp)
  bh <- basehaz(fit, newdata = data.frame(lp = ref))[, c("time", "hazard")]
  bh$hazard <- bh$hazard * exp(-ref)
  bh
}

# 指数倾斜密度比 ω(x)=exp(θᵀz)，z=(1, 标准化x)：
#   θ̂ = argmin (1/n_k)Σ exp(θᵀz_k) − (1/n_d)Σ θᵀz_d + λ‖θ_{-0}‖²/2
tilting_weights <- function(X_source, X_deploy, lambda = 1e-3) {
  mu <- colMeans(X_deploy); sdv <- apply(X_deploy, 2, sd); sdv[sdv < 1e-8] <- 1
  Zs <- cbind(1, sweep(sweep(X_source, 2, mu), 2, sdv, "/"))
  Zd <- cbind(1, sweep(sweep(X_deploy, 2, mu), 2, sdv, "/"))
  zd_bar <- colMeans(Zd)
  obj <- function(th) mean(exp(Zs %*% th)) - sum(zd_bar * th) + lambda * sum(th[-1]^2) / 2
  grd <- function(th) {
    e <- as.numeric(exp(Zs %*% th))
    colMeans(Zs * e) - zd_bar + lambda * c(0, th[-1])
  }
  th <- optim(rep(0, ncol(Zs)), obj, grd, method = "BFGS", control = list(maxit = 500))$par
  w <- as.numeric(exp(Zs %*% th))
  q <- quantile(w, c(.10, .90))
  w <- pmin(pmax(w, q[1]), q[2])
  w / mean(w)
}

cv_en_cox <- function(X, y, weights = NULL, offset = NULL, seed = SEED, nfolds = 5, type.measure = "C") {
  set.seed(seed)
  suppressWarnings(glmnet::cv.glmnet(X, y, family = "cox", alpha = EN_ALPHA_TRANSFER, weights = weights,
                                     offset = offset, nfolds = nfolds, type.measure = type.measure, standardize = TRUE))
}
en_coef <- function(cv, s = "lambda.min") as.numeric(coef(cv, s = s))

# 两步迁移（论文公式）：初始估计用 源+目标 的加权分层偏似然，再在目标上估计校正 δ
two_step_transfer <- function(Xs, ys, ws, Xt, yt, wt = NULL, seed = SEED) {
  X <- rbind(Xs, Xt)
  y <- glmnet::stratifySurv(Surv(c(ys[, 1], yt[, 1]), c(ys[, 2], yt[, 2])),
                            c(rep(1L, nrow(Xs)), rep(2L, nrow(Xt))))
  w <- c(ws, if (is.null(wt)) rep(1, nrow(Xt)) else wt)
  b_init <- en_coef(cv_en_cox(X, y, weights = w, seed = seed))
  off <- as.numeric(Xt %*% b_init)
  delta <- en_coef(cv_en_cox(Xt, yt, weights = wt, offset = off, seed = seed + 1L))
  b_init + delta
}

# 论文的可迁移性判定：目标训练集内 V 折，比较 目标单独 与 两步迁移 的留出 C-index
transferability_delta_c <- function(Xs, ys, ws, Xt, yt, V = 5L, seed = SEED) {
  folds <- make_stratified_folds(yt[, 2], V, seed + 77L)
  d <- vapply(seq_len(V), function(v) {
    va <- folds[[v]]; fi <- setdiff(seq_len(nrow(Xt)), va)
    b_t <- en_coef(cv_en_cox(Xt[fi, ], yt[fi, ], seed = seed + v))
    b_tl <- two_step_transfer(Xs, ys, ws, Xt[fi, ], yt[fi, ], seed = seed + v)
    calc_cindex(yt[va, 1], yt[va, 2], Xt[va, ] %*% b_tl) - calc_cindex(yt[va, 1], yt[va, 2], Xt[va, ] %*% b_t)
  }, numeric(1))
  mean(d)
}

fit_transfer_strategies <- function(ukb_sub, simple_bundle, tr, te, flex = list(), seed = SEED) {
  beta_ukb <- simple_bundle$coefficients[PREDICTORS]
  map_ukb <- simple_bundle$calib_dev
  Xtr <- as.matrix(tr[, PREDICTORS]); Xte <- as.matrix(te[, PREDICTORS])
  ytr <- Surv(tr$diabetes_survival_time, tr$diabetes_event)
  bh_of <- function(lp_tr) cox_basehaz_offset(tr$diabetes_survival_time, tr$diabetes_event, lp_tr)
  lin <- function(b) list(lp = as.numeric(Xte %*% b), bh = bh_of(as.numeric(Xtr %*% b)), beta = b)
  out <- list()

  # coxph 的 lp 以 UKB 均值中心化；冻结模型必须与 bundle 一致
  lp_frozen <- as.numeric(sweep(Xte, 2, simple_bundle$fit$means[PREDICTORS]) %*% beta_ukb)
  out$S0_Frozen <- list(lp = map_ukb$beta * lp_frozen, bh = map_ukb$basehaz)
  lp_tr <- as.numeric(Xtr %*% beta_ukb); lp_te <- as.numeric(Xte %*% beta_ukb)
  out$S1_Recal_baseline <- list(lp = lp_te, bh = bh_of(lp_tr))
  g <- coef(coxph(ytr ~ lp_tr))[1]
  out$S2_Recal_slope <- list(lp = g * lp_te, bh = bh_of(g * lp_tr))

  out$S3_Cox_target <- lin(en_coef(cv_en_cox(Xtr, ytr, seed = seed)))

  Xs <- as.matrix(ukb_sub[, PREDICTORS]); ys <- Surv(ukb_sub$diabetes_survival_time, ukb_sub$diabetes_event)
  out$S4_CoxTL_naive <- lin(two_step_transfer(Xs, ys, rep(1, nrow(Xs)), Xtr, ytr, seed = seed))

  # CoxRTL：部署协变量 = 目标训练集协变量
  ws <- tilting_weights(Xs, Xtr)
  dC <- transferability_delta_c(Xs, ys, ws, Xtr, ytr, seed = seed)
  b_rtl <- if (dC > 0) two_step_transfer(Xs, ys, ws, Xtr, ytr, seed = seed) else
    en_coef(cv_en_cox(Xtr, ytr, seed = seed))   # 源不可迁移：退化为（ω0≡1 的）Cox-Rt
  out$S5_CoxRTL <- c(lin(b_rtl), list(delta_c = dC, transferable = dC > 0))

  for (m in names(flex)) {
    s_tr <- flex[[m]]$tr; s_te <- flex[[m]]$te
    out[[paste0("S1_Recal_baseline_", m)]] <- list(lp = s_te, bh = bh_of(s_tr))
    gm <- coef(coxph(ytr ~ s_tr))[1]
    out[[paste0("S2_Recal_slope_", m)]] <- list(lp = gm * s_te, bh = bh_of(gm * s_tr))
    # 灵活模型 + CoxRTL 第二步：以 UKB 灵活模型分数为 offset，在目标训练集上用弹性网估计
    # 9 个变量的线性校正 δ（去偏），基线风险取目标
    d6 <- en_coef(cv_en_cox(Xtr, ytr, offset = s_tr, seed = seed + 5L))
    out[[paste0("S6_Debias_", m)]] <- list(lp = s_te + as.numeric(Xte %*% d6), bh = bh_of(s_tr + as.numeric(Xtr %*% d6)),
                                           beta = d6)
    # S7：斜率重校准 + 去偏同时估计。协变量为 (UKB 分数, 9 个变量)，分数不惩罚（估计其斜率），
    # 9 个变量的校正 δ 用弹性网惩罚。S6 把分数系数固定为 1，无法修正分数本身过陡的问题。
    XS_tr <- cbind(score = s_tr, Xtr); XS_te <- cbind(score = s_te, Xte)
    set.seed(seed + 6L)
    cv7 <- suppressWarnings(glmnet::cv.glmnet(XS_tr, ytr, family = "cox", alpha = EN_ALPHA_TRANSFER, nfolds = 5,
                                              type.measure = "C", standardize = TRUE,
                                              penalty.factor = c(0, rep(1, ncol(Xtr)))))
    b7 <- as.numeric(coef(cv7, s = "lambda.min"))
    out[[paste0("S7_SlopeDebias_", m)]] <- list(lp = as.numeric(XS_te %*% b7), bh = bh_of(as.numeric(XS_tr %*% b7)),
                                                beta = b7[-1], score_slope = b7[1])
  }
  out
}

transfer_crossfit <- function(cohort, ukb, simple_bundle, output_dir, flex_bundles = list(),
                              k = 5L, n_boot = 200L, ukb_n = 50000L, workers = WORKERS) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  df <- with_cohort_attr(cohort)
  time <- df$diabetes_survival_time; event <- df$diabetes_event
  t0 <- choose_eval_horizon(time, event)
  flex_all <- lapply(flex_bundles, model_score, df = df)
  set.seed(SEED)
  ukb_sub <- ukb[sample.int(nrow(ukb), min(ukb_n, nrow(ukb))), ]

  folds <- make_stratified_folds(event, k, SEED + 31L)
  preds <- list(); fold_info <- list(); betas <- list(); fold_c <- list()
  for (f in seq_len(k)) {
    te_idx <- folds[[f]]; tr_idx <- setdiff(seq_len(nrow(df)), te_idx)
    flex <- lapply(flex_all, function(s) list(tr = s[tr_idx], te = s[te_idx]))
    st <- fit_transfer_strategies(ukb_sub, simple_bundle, df[tr_idx, ], df[te_idx, ], flex, seed = SEED + f)
    fold_info[[f]] <- data.frame(Fold = f, CoxRTL_delta_C = st$S5_CoxRTL$delta_c,
                                 UKB_transferable = st$S5_CoxRTL$transferable)
    for (s in grep("^S[34567]_", names(st), value = TRUE)) {
      betas[[length(betas) + 1]] <- data.frame(Fold = f, Strategy = s, Predictor = PREDICTORS, beta = st[[s]]$beta)
    }
    fold_c[[f]] <- data.frame(Fold = f, Method = names(st), C_index_within_fold = vapply(names(st), function(s)
      calc_cindex(time[te_idx], event[te_idx], st[[s]]$lp), numeric(1)))
    for (s in names(st)) {
      preds[[s]] <- rbind(preds[[s]], data.frame(row = te_idx, lp = st[[s]]$lp,
                                                 risk = risk_from_mapping(st[[s]]$lp, 1, st[[s]]$bh, t0)))
    }
    message(sprintf("  [%s] fold %d/%d 完成；CoxRTL ΔC=%.4f", cohort$name, f, k, st$S5_CoxRTL$delta_c))
  }
  preds <- lapply(preds, function(p) p[order(p$row), ])
  dummy_bh <- data.frame(time = 0, hazard = 0)
  # 交叉拟合时每折的线性预测值尺度不同，不能跨折直接比较；汇总时用各折已校准的 t0 风险
  # 作为排序分数（跨折可比），区分度指标据此计算。各折内的 C-index 另见 within_fold 表。
  metric_one <- function(idx) bind_rows(lapply(names(preds), function(s) {
    p <- preds[[s]]
    metric_row(time[idx], event[idx], qlogis(p$risk[idx]), p$risk[idx], 1, dummy_bh, t0, s, include_ibs = FALSE)
  }))
  point <- metric_one(seq_len(nrow(df)))
  boot <- par_lapply(seq_len(n_boot), function(b) {
    set.seed(as.integer(SEED + b * 10007L))
    tryCatch(mutate(metric_one(sample.int(nrow(df), replace = TRUE)), Bootstrap = b), error = function(e) NULL)
  }, workers = workers)
  boot <- bind_rows(boot[!vapply(boot, is.null, logical(1))])
  drop <- c("Global_calibration_slope", "IBS_0_t0")
  ci <- ci_table(point[, setdiff(names(point), drop)], boot[, setdiff(names(boot), drop)], "Method") %>%
    mutate(Cohort = cohort$name, Horizon_years = t0, .before = 1)
  write_csv(bind_rows(lapply(names(preds), function(s) data.frame(Method = s, id = df$id[preds[[s]]$row],
                                                                   time = time[preds[[s]]$row], event = event[preds[[s]]$row],
                                                                   risk = preds[[s]]$risk))),
            file.path(output_dir, "crossfitted_predictions.csv"))
  write_csv(point, file.path(output_dir, "transfer_point_metrics.csv"))
  write_csv(ci, file.path(output_dir, "transfer_metrics_with_95CI.csv"))
  fc <- bind_rows(fold_c) %>% group_by(Method) %>%
    summarise(C_index_mean_within_fold = mean(C_index_within_fold), SD = sd(C_index_within_fold), .groups = "drop") %>%
    mutate(Cohort = cohort$name, .before = 1)
  write_csv(fc, file.path(output_dir, "transfer_within_fold_cindex.csv"))
  write_csv(bind_rows(fold_info), file.path(output_dir, "CoxRTL_transferability_by_fold.csv"))
  write_csv(bind_rows(betas), file.path(output_dir, "coefficients_by_fold.csv"))
  list(ci = ci, horizon = t0, fold_info = bind_rows(fold_info), within_fold_c = fc)
}
