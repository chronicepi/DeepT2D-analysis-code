# 冻结模型比较的随机效应合并（五个外部队列）；差值为 对比模型 − 冻结 DeepT2D
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) { f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); root <- normalizePath(file.path(dirname(f), "..")) }
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8"); suppressPackageStartupMessages(library(metafor))
OUT <- file.path(OUTPUT_ROOT, "41_revision")
a <- read_csv(file.path(OUT, "revision_metrics_with_95CI.csv"), show_col_types = FALSE) %>%
  filter(Cohort %in% c("ELSA_2008", "HRS_2016"), Strategy %in% c("UK", "published", "glycaemic", "cox9"))
b <- read_csv(file.path(OUT, "china_cohorts_frozen_vs_published.csv"), show_col_types = FALSE)
x <- bind_rows(a, b) %>% filter(Metric %in% c("C_index", "Diff_vs_reference_C_index", "OE_ratio", "AUC_t0", "Calibration_slope", "Brier")) %>%
  filter(!(Method == "DeepT2D" & Metric == "Diff_vs_reference_C_index"))
pool <- function(d) {
  lg <- d$Metric[1] == "OE_ratio"; yi <- if (lg) log(d$Estimate) else d$Estimate; sei <- if (lg) d$SE / d$Estimate else d$SE
  f <- rma(yi = yi, sei = sei, method = "REML"); p <- predict(f); tr <- if (lg) exp else identity
  data.frame(Cohorts = nrow(d), Pooled = tr(p$pred), CI_low = tr(p$ci.lb), CI_high = tr(p$ci.ub), PI_low = tr(p$pi.lb), PI_high = tr(p$pi.ub), I2 = f$I2)
}
res <- bind_rows(lapply(split(x, list(x$Metric, x$Method), drop = TRUE), function(d) cbind(Metric = d$Metric[1], Method = d$Method[1], pool(d))))
write_csv(res, file.path(OUT, "frozen_meta_pooled.csv"))

# 前 20% 预测风险人群中未来病例的比例（灵敏度）：logit 尺度随机效应合并（五个外部队列）
cu <- read_csv(file.path(OUT, "clinical_utility.csv"), show_col_types = FALSE) %>%
  filter(Cohort %in% EXTERNAL_COHORTS, grepl("^Top20_sensitivity\\|", Metric))
cu$Method <- sub("\\|.*", "", sub("^Top20_sensitivity\\|", "", cu$Metric))
top <- bind_rows(lapply(split(cu, cu$Method), function(d) {
  yi <- qlogis(d$Estimate); sei <- (qlogis(pmin(d$Upper_95, 0.999)) - qlogis(pmax(d$Lower_95, 0.001))) / (2 * 1.96)
  f <- rma(yi = yi, sei = sei, method = "REML"); p <- predict(f)
  data.frame(Method = d$Method[1], Pooled = plogis(p$pred), CI_low = plogis(p$ci.lb), CI_high = plogis(p$ci.ub))
}))
write_csv(top, file.path(OUT, "frozen_top20_pooled.csv"))
