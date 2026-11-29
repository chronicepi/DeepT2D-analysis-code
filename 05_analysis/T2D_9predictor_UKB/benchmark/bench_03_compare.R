cmd <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- normalizePath(file.path(dirname(cmd), ".."))
Sys.setenv(T2D9_CODE_ROOT = root)
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")

BENCH_DIR <- file.path(OUTPUT_ROOT, "model_benchmark")
N_BOOT <- env_int("T2D9_BENCH_BOOT", 200L)
dat <- read_csv(file.path(BENCH_DIR, "ukb_benchmark_data.csv"), show_col_types = FALSE,
                col_types = cols(id = col_character(), split = col_character(), .default = col_double()))
files <- list.files(file.path(BENCH_DIR, "scores"), pattern = "\\.csv$", full.names = TRUE)
scores <- lapply(files, function(f) read_csv(f, show_col_types = FALSE, col_types = cols(id = col_character(), split = col_character(), score = col_double())))
names(scores) <- sub("\\.csv$", "", basename(files))

BT <- dat[dat$split != "A", c("id", "split", "time", "event")]
S <- sapply(scores, function(s) s$score[match(BT$id, s$id)])
keep <- colSums(!is.finite(S)) == 0
if (any(!keep)) message("缺失分数的模型被剔除：", paste(colnames(S)[!keep], collapse = ", "))
S <- S[, keep, drop = FALSE]
isB <- BT$split == "B"; isT <- BT$split == "T"

# ------------------------ 堆叠：在 B 上学习非负权重 -----------------------
zB <- scale(S[isB, , drop = FALSE])
z_all <- scale(S, center = attr(zB, "scaled:center"), scale = attr(zB, "scaled:scale"))
fit_stack <- function(cols) {
  if (length(cols) == 1) return(setNames(1, cols))
  y <- Surv(BT$time[isB], BT$event[isB])
  f <- glmnet_cox(zB[, cols, drop = FALSE], y, alpha = 0, lambda = c(1e-2, 1e-3, 1e-4), lower.limits = 0)
  w <- as.numeric(coef(f, s = 1e-4)); names(w) <- cols
  w / sum(w)
}
base_models <- setdiff(colnames(S), grep("^ensemble_base_", colnames(S), value = TRUE))
stacks <- list(
  stack_all = base_models,
  stack_nonlinear = intersect(c("cox_spline_int", "xgb_cox", "aorsf", "rsf", "gamboost", "deepsurv", "coxse"), colnames(S))
)
weights <- list()
for (nm in names(stacks)) {
  if (length(stacks[[nm]]) < 2) next
  w <- fit_stack(stacks[[nm]])
  weights[[nm]] <- w
  S <- cbind(S, setNames(data.frame(z_all[, names(w), drop = FALSE] %*% w), nm))
  message(nm, " 权重：", paste(sprintf("%s=%.2f", names(w), w), collapse = ", "))
}
S <- as.matrix(S)

# ---------------- Super Learner：以 5 年 IPCW Brier 为损失 --------------------
score_to_risk <- function(s_fit, t_fit, e_fit, s_new, t0 = 5) {
  cal <- coxph(Surv(t_fit, e_fit) ~ s_fit)
  risk_from_mapping(s_new, coef(cal)[1], basehaz(cal, centered = FALSE), t0)
}
tB <- BT$time[isB]; eB <- BT$event[isB]
set.seed(SEED)
fold <- sample(rep(1:2, length.out = sum(isB)))
# 只纳入最终会在完整 UKB 上重拟合、可部署到外部队列的模型，保证 Super Learner 可外推
sl_models <- intersect(c("simplecox", "cox_spline_int", "xgb_cox", "deepsurv", "coxse"), base_models)
RB <- sapply(sl_models, function(m) {
  s <- S[isB, m]; r <- numeric(length(s))
  for (k in 1:2) r[fold == k] <- score_to_risk(s[fold != k], tB[fold != k], eB[fold != k], s[fold == k])
  r
})
RT <- sapply(sl_models, function(m) score_to_risk(S[isB, m], tB, eB, S[isT, m]))
zB5 <- ipcw_binary_data(tB, eB, 5)
brier_w <- function(par) {
  w <- exp(par) / sum(exp(par))
  1e4 * sum(zB5$w * (zB5$y - RB %*% w)^2) / length(tB)   # 放大 1e4：Brier≈0.008，否则优化器立即判定收敛
}
opt <- optim(rep(0, length(sl_models)), brier_w, method = "Nelder-Mead",
             control = list(maxit = 20000, reltol = 1e-12))
opt <- optim(opt$par, brier_w, method = "BFGS", control = list(maxit = 2000, reltol = 1e-14))
message(sprintf("Super Learner：B 集 IPCW-Brier 由等权 %.6f 降至 %.6f", brier_w(rep(0, length(sl_models))) / 1e4, opt$value / 1e4))
w_sl <- setNames(exp(opt$par) / sum(exp(opt$par)), sl_models)
weights$superlearner_brier <- w_sl
message("superlearner_brier 权重：", paste(sprintf("%s=%.2f", names(w_sl), w_sl), collapse = ", "))
sl_score <- numeric(nrow(BT))
# 以 logit(组合风险) 作为分数：后续统一的 Cox 映射在 logit 尺度上近似线性（与外部部署的 bundle 一致）
sl_score[isB] <- qlogis(RB %*% w_sl)
sl_score[isT] <- qlogis(RT %*% w_sl)
S <- cbind(S, superlearner_brier = sl_score)
write_csv(bind_rows(lapply(names(weights), function(n) data.frame(stack = n, model = names(weights[[n]]), weight = weights[[n]]))),
          file.path(BENCH_DIR, "stacking_weights.csv"))

# ------------------------ T 上的指标 --------------------------------------
tT <- BT$time[isT]; eT <- BT$event[isT]
metrics_T <- function(s_B, s_T, t0 = 5) {
  # 分数→5年风险的映射只在 B 上估计（Cox 校准），然后在 T 上评估
  cal <- coxph(Surv(BT$time[isB], BT$event[isB]) ~ s_B)
  bh <- basehaz(cal, centered = FALSE)
  risk <- risk_from_mapping(s_T, coef(cal)[1], bh, t0)
  c(C_index = calc_cindex(tT, eT, s_T), AUC_5y = auc_time_t0(tT, eT, s_T, t0),
    Brier_5y = brier_ipcw(tT, eT, risk, t0),
    Calibration_slope_5y = unname(calibration_ipcw(tT, eT, risk, t0)["Slope"]),
    OE_5y = km_risk(tT, eT, t0) / mean(risk))
}
point <- t(sapply(colnames(S), function(m) metrics_T(S[isB, m], S[isT, m])))

set.seed(SEED)
boot_idx <- replicate(N_BOOT, sample.int(sum(isT), replace = TRUE), simplify = FALSE)
boot_c <- sapply(colnames(S), function(m) {
  s <- S[isT, m]
  vapply(boot_idx, function(i) calc_cindex(tT[i], eT[i], s[i]), numeric(1))
})
ref <- intersect(c("simplecox", "ensemble"), colnames(S))
res <- data.frame(Model = colnames(S), point, check.names = FALSE)
res$C_L95 <- apply(boot_c, 2, quantile, .025); res$C_U95 <- apply(boot_c, 2, quantile, .975)
for (r in ref) {
  d <- boot_c - boot_c[, r]
  res[[paste0("dC_vs_", r)]] <- res$C_index - res$C_index[res$Model == r]
  res[[paste0("dC_vs_", r, "_L95")]] <- apply(d, 2, quantile, .025)
  res[[paste0("dC_vs_", r, "_U95")]] <- apply(d, 2, quantile, .975)
}
res$B_C_index <- sapply(colnames(S), function(m) calc_cindex(BT$time[isB], BT$event[isB], S[isB, m]))
res <- res[order(-res$C_index), ]
write_csv(res, file.path(BENCH_DIR, "benchmark_UKB_test_results.csv"))
options(width = 220)
print(format(res[, c("Model", "B_C_index", "C_index", "C_L95", "C_U95", "AUC_5y", "Brier_5y",
                     "Calibration_slope_5y", intersect(c("dC_vs_ensemble", "dC_vs_ensemble_L95", "dC_vs_ensemble_U95"), names(res)))],
             digits = 4), row.names = FALSE)
