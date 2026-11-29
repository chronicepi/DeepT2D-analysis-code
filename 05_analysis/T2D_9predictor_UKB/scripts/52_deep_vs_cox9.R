# DeepT2D（冻结）v 九变量 Cox（线性 / 样条），均在英格兰开发后固定；配对 bootstrap 1000 次；五个外部队列随机效应合并
args <- commandArgs(TRUE); root <- args[1]; out <- args[2]; NB <- 1000L
Sys.setenv(T2D9_CODE_ROOT = root)
suppressMessages(source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")); suppressPackageStartupMessages({library(metafor); library(parallel)})
RV <- file.path(OUTPUT_ROOT, "41_revision")
M <- c(DeepT2D = "DeepT2D|UK", Cox9Linear = "Cox9Linear|cox9", Cox9Spline = "Cox9Spline|cox9")
KAPPA <- sqrt(8 / pi)
r2d <- function(t, e, r) { z <- qnorm((rank(r) - 3 / 8) / (length(r) + 1 / 4)); D <- unname(coef(coxph(Surv(t, e) ~ I(z / KAPPA))))
  100 * (D^2 / KAPPA^2) / (pi^2 / 6 + D^2 / KAPPA^2) }
stats <- function(t, e, R, t0) {
  z <- ipcw_binary_data(t, e, t0); n <- length(t); obs <- sum(z$w * z$y) / n
  out <- c()
  for (m in names(M)) {
    r <- R[, m]; cal <- calibration_ipcw(t, e, r, t0)
    top <- r >= quantile(r, 0.8)
    out[paste0(c("C|", "R2D|", "Slope|", "OE|", "Brier|", "Top20|"), m)] <-
      c(calc_cindex(t, e, r), r2d(t, e, r), cal[["Slope"]], obs / mean(r), brier_ipcw(t, e, r, t0), sum(z$w * z$y * top) / sum(z$w * z$y))
  }
  for (m in c("Cox9Linear", "Cox9Spline")) {
    out[paste0("dC|", m)] <- out[["C|DeepT2D"]] - out[[paste0("C|", m)]]
    out[paste0("dR2D|", m)] <- out[["R2D|DeepT2D"]] - out[[paste0("R2D|", m)]]
    out[paste0("dTop20|", m)] <- out[["Top20|DeepT2D"]] - out[[paste0("Top20|", m)]]
    pn <- rank(R[, "DeepT2D"]); po <- rank(R[, m]); ev <- z$w * z$y; ne <- z$w * (1 - z$y) * (z$w > 0)
    out[paste0("NRI_events|", m)] <- 100 * (sum(ev * (pn > po)) - sum(ev * (pn < po))) / sum(ev)
    out[paste0("NRI_nonevents|", m)] <- 100 * (sum(ne * (pn < po)) - sum(ne * (pn > po))) / sum(ne)
  }
  out
}
res <- list()
for (nm in c("UKB_Scotland_Wales", EXTERNAL_COHORTS)) {
  p <- read.csv(file.path(RV, nm, "predictions.csv")); p$Key <- paste(p$Method, p$Strategy, sep = "|")
  base <- p[p$Key == M[["DeepT2D"]], ]
  R <- sapply(M, function(k) { z <- p[p$Key == k, ]; z$risk[match(base$id, z$id)] })
  t <- base$time; e <- base$event; t0 <- choose_eval_horizon(t, e)
  pt <- stats(t, e, R, t0)
  bs <- do.call(cbind, mclapply(seq_len(NB), function(b) { set.seed(20261009 + b); i <- sample.int(length(t), replace = TRUE)
    tryCatch(stats(t[i], e[i], R[i, ], t0), error = function(err) rep(NA_real_, length(pt))) }, mc.cores = 8))
  res[[nm]] <- data.frame(Cohort = nm, N = length(t), Events_t0 = sum(e == 1 & t <= t0), t0 = t0, Key = names(pt), Estimate = pt,
                          SE = apply(bs, 1, sd, na.rm = TRUE), Lower = apply(bs, 1, quantile, .025, na.rm = TRUE), Upper = apply(bs, 1, quantile, .975, na.rm = TRUE))
  message("done ", nm)
}
A <- do.call(rbind, res); write.csv(A, file.path(out, "deep_vs_cox9_by_cohort.csv"), row.names = FALSE)
E <- A[A$Cohort %in% EXTERNAL_COHORTS, ]
P <- do.call(rbind, lapply(split(E, E$Key), function(d) {
  lg <- grepl("^OE", d$Key[1]); yi <- if (lg) log(d$Estimate) else d$Estimate; sei <- if (lg) d$SE / d$Estimate else d$SE
  f <- rma(yi = yi, sei = pmax(sei, 1e-8), method = "REML"); pr <- predict(f); tr <- if (lg) exp else identity
  data.frame(Key = d$Key[1], Pooled = tr(pr$pred), Lower = tr(pr$ci.lb), Upper = tr(pr$ci.ub), I2 = f$I2)
}))
write.csv(P, file.path(out, "deep_vs_cox9_pooled.csv"), row.names = FALSE)
