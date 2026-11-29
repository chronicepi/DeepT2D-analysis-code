# 第15步：跨外部队列随机效应 meta 分析（REML），报告合并估计、I² 与 95% 预测区间
#   C-index、校准斜率：原尺度合并；O/E：log 尺度合并；与本框架的差值：原尺度合并
#   标准误取自各队列 1000 次配对 bootstrap 的标准差
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(metafor))
IN <- file.path(OUTPUT_ROOT, "13_main_comparison", "ALL_comparison_metrics_with_95CI.csv")
OUT <- file.path(OUTPUT_ROOT, "14_meta_analysis")
dir.create(OUT, showWarnings = FALSE)
x <- read_csv(IN, show_col_types = FALSE)

pool <- function(d, log_scale = FALSE) {
  d <- d[is.finite(d$Estimate) & is.finite(d$SE) & d$SE > 0, ]
  if (nrow(d) < 2) return(NULL)
  yi <- if (log_scale) log(d$Estimate) else d$Estimate
  # log(O/E) 的标准误用 delta 法：SE(log x) ≈ SE(x)/x
  sei <- if (log_scale) d$SE / d$Estimate else d$SE
  fit <- tryCatch(rma(yi = yi, sei = sei, method = "REML"), error = function(e) rma(yi = yi, sei = sei, method = "DL"))
  pr <- predict(fit)
  tr <- if (log_scale) exp else identity
  data.frame(Cohorts = nrow(d), Pooled = tr(pr$pred), CI_low = tr(pr$ci.lb), CI_high = tr(pr$ci.ub),
             PI_low = tr(pr$pi.lb), PI_high = tr(pr$pi.ub), I2 = fit$I2, Tau2 = fit$tau2, P_value = fit$pval)
}

metrics <- c(C_index = FALSE, AUC_t0 = FALSE, Calibration_slope = FALSE, OE_ratio = TRUE, Brier = FALSE,
             Diff_vs_reference_C_index = FALSE, Diff_vs_reference_AUC_t0 = FALSE, Diff_vs_reference_Brier = FALSE)
res <- bind_rows(lapply(names(metrics), function(mt) {
  x %>% filter(Metric == mt) %>% group_by(Method, Strategy) %>% group_modify(~ {
    r <- pool(.x, metrics[[mt]]); if (is.null(r)) tibble() else as_tibble(r)
  }) %>% ungroup() %>% mutate(Metric = mt, .before = 1)
}))
# 与参照自身的差值恒为 0，删去
res <- res %>% filter(!(grepl("^Diff_vs_reference", Metric) & Method == "DeepT2D" & Strategy == "S7"))
write_csv(res, file.path(OUT, "meta_analysis_pooled.csv"))

# 主要比较表：本框架（DeepSurv+S7）vs 各经典评分+S2 与 Simple Cox+S2
fmt <- function(a, b, c, d = 3) sprintf(paste0("%.", d, "f (%.", d, "f to %.", d, "f)"), a, b, c)
prim <- res %>% filter((Method == "DeepT2D" & Strategy == "S7") | Strategy == "S2") %>%
  filter(Metric %in% c("C_index", "Calibration_slope", "OE_ratio", "Diff_vs_reference_C_index")) %>%
  mutate(Value = fmt(Pooled, CI_low, CI_high), PI = sprintf("%.3f to %.3f", PI_low, PI_high)) %>%
  select(Metric, Method, Strategy, Value, PI, I2)
write_csv(prim, file.path(OUT, "primary_comparison_pooled.csv"))
options(width = 200); print(prim, n = Inf)
