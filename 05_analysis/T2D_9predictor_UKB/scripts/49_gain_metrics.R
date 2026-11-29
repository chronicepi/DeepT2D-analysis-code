# 固定模型相对已发表评分的增益（只用不依赖校准的指标），五个外部队列随机效应合并
#   R²_D（Royston D 统计量换算的解释变异，%）；最高 v 最低五分位预测风险的风险比；
#   基于百分位排序的连续净重分类改善（NRI，DeepT2D v 各评分；病例 / 非病例 / 合计，%）
#   不确定性：各队列配对 bootstrap；合并：REML 随机效应（HR 取对数尺度）
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) { f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); root <- normalizePath(file.path(dirname(f), "..")) }
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8"); suppressPackageStartupMessages(library(metafor))
OUT <- file.path(OUTPUT_ROOT, "41_revision")
NB <- env_int("T2D9_N_BOOT", 20L)
COMP5 <- c("QDiabetes", "QDiabetesC", "TOPICS6", "ARIC", "FOS", "CDRS", "NCDRS", "HbA1c", "HbA1cGlucose", "Cox9Linear"); MODELS <- c("DeepT2D", COMP5)
KAPPA <- sqrt(8 / pi)

royston_r2 <- function(time, event, risk) {
  n <- length(risk); z <- qnorm((rank(risk, ties.method = "average") - 3 / 8) / (n + 1 / 4))
  D <- unname(coef(coxph(Surv(time, event) ~ I(z / KAPPA)))[1])
  100 * (D^2 / KAPPA^2) / (pi^2 / 6 + D^2 / KAPPA^2)
}
hr_q5q1 <- function(time, event, risk) {
  q <- cut(rank(risk, ties.method = "first") / length(risk), c(0, .2, .4, .6, .8, 1), labels = FALSE)
  unname(exp(coef(coxph(Surv(time, event) ~ factor(q)))[4]))
}
nri_rank <- function(time, event, r_new, r_old, t0) {
  pn <- rank(r_new) / length(r_new); po <- rank(r_old) / length(r_old)
  up <- pn > po; dn <- pn < po
  z <- ipcw_binary_data(time, event, t0); w <- z$w; y <- z$y
  e <- w * (y == 1L); ne <- w * (y == 0L)
  nri_e <- 100 * (sum(e * up) - sum(e * dn)) / sum(e); nri_ne <- 100 * (sum(ne * dn) - sum(ne * up)) / sum(ne)
  c(NRI_events = nri_e, NRI_nonevents = nri_ne, NRI_total = nri_e + nri_ne)
}

one_cohort <- function(nm) {
  p <- read_csv(file.path(OUT, nm, "predictions.csv"), show_col_types = FALSE, col_types = cols(id = col_character())) %>%
    filter(Strategy %in% c("UK", "published", "glycaemic", "cox9"))
  ids <- unique(p$id); base <- p[p$Method == "DeepT2D", ]; base <- base[match(ids, base$id), ]
  R <- sapply(MODELS, function(m) { z <- p[p$Method == m, ]; z$risk[match(ids, z$id)] })
  time <- base$time; event <- base$event; t0 <- choose_eval_horizon(time, event)
  stat <- function(idx) {
    tt <- time[idx]; ee <- event[idx]; RR <- R[idx, , drop = FALSE]
    r2 <- sapply(MODELS, function(m) royston_r2(tt, ee, RR[, m])); hr <- sapply(MODELS, function(m) hr_q5q1(tt, ee, RR[, m]))
    nri <- sapply(COMP5, function(m) nri_rank(tt, ee, RR[, "DeepT2D"], RR[, m], t0))
    c(setNames(r2, paste0("R2D|", MODELS)), setNames(r2["DeepT2D"] - r2[COMP5], paste0("dR2D|", COMP5)), setNames(log(hr), paste0("logHR|", MODELS)),
      setNames(as.vector(nri), paste0(rep(rownames(nri), length(COMP5)), "|", rep(COMP5, each = nrow(nri)))))
  }
  pt <- stat(seq_along(time))
  bs <- simplify2array(par_lapply(seq_len(NB), function(b) { set.seed(SEED + b); stat(sample.int(length(time), replace = TRUE)) }))
  data.frame(Cohort = nm, Key = names(pt), Estimate = pt, SE = apply(bs, 1, sd, na.rm = TRUE),
             Lower_95 = apply(bs, 1, quantile, .025, na.rm = TRUE), Upper_95 = apply(bs, 1, quantile, .975, na.rm = TRUE))
}
byc <- bind_rows(lapply(c("UKB_Scotland_Wales", EXTERNAL_COHORTS), one_cohort))
write_csv(byc, file.path(OUT, "gain_metrics_by_cohort.csv"))
ext <- byc %>% filter(Cohort %in% EXTERNAL_COHORTS)
pool <- bind_rows(lapply(split(ext, ext$Key), function(d) {
  f <- rma(yi = d$Estimate, sei = pmax(d$SE, 1e-6), method = "REML"); pr <- predict(f)
  tr <- if (grepl("^logHR", d$Key[1])) exp else identity
  data.frame(Key = d$Key[1], Pooled = tr(pr$pred), CI_low = tr(pr$ci.lb), CI_high = tr(pr$ci.ub))
}))
write_csv(pool, file.path(OUT, "gain_metrics_pooled.csv"))
print(pool %>% mutate(across(where(is.numeric), ~ round(.x, 2))) %>% as.data.frame())
