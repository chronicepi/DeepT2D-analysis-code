# 第5步：敏感性分析 —— 把发病时间当作区间删失（Turnbull NPMLE），重新评估冻结模型
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")

bundles <- list(
  Ensemble = readRDS(file.path(DIRS$development, "ensemble_bundle_UKB_9predictor.rds")),
  SimpleCox = readRDS(file.path(DIRS$development, "simplecox_bundle_UKB_9predictor.rds"))
)
cohort_filter <- Sys.getenv("T2D9_COHORTS", unset = "")
todo <- if (nzchar(cohort_filter)) strsplit(cohort_filter, ",")[[1]] else EXTERNAL_COHORTS

res <- list()
for (nm in todo) {
  message(sprintf("== [%s] 区间删失敏感性分析，bootstrap=%d", nm, N_INTERVAL_BOOT))
  cohort <- readRDS(file.path(DIRS$cohorts, paste0(nm, ".rds")))
  res[[nm]] <- external_validate_interval(cohort, bundles, file.path(DIRS$external_int, nm))
  print(res[[nm]]$ci %>% filter(Metric %in% c("C_index", "AUC_t0", "Brier_t0", "OE_ratio")))
}
write_csv(bind_rows(lapply(res, `[[`, "ci")), file.path(DIRS$external_int, "ALL_metrics_with_95CI.csv"))
write_csv(bind_rows(lapply(res, `[[`, "ci_pair")), file.path(DIRS$external_int, "ALL_paired_Ensemble_minus_SimpleCox_95CI.csv"))
