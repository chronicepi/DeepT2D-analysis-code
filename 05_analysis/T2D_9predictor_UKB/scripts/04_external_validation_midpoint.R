# 第4步：主分析 —— 冻结的 UKB 模型在各外部队列验证（日期不明者用区间中点）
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
  message(sprintf("== [%s] 中点法外部验证，bootstrap=%d", nm, N_EXTERNAL_BOOT))
  cohort <- readRDS(file.path(DIRS$cohorts, paste0(nm, ".rds")))
  res[[nm]] <- external_validate_midpoint(cohort, bundles, file.path(DIRS$external_mid, nm))
  print(res[[nm]]$ci %>% filter(Method == "A_Frozen", Metric %in% c("C_index", "AUC_t0", "Brier_t0", "OE_ratio")))
}
write_csv(bind_rows(lapply(res, `[[`, "ci")), file.path(DIRS$external_mid, "ALL_metrics_with_95CI.csv"))
write_csv(bind_rows(lapply(res, `[[`, "ci_pair")), file.path(DIRS$external_mid, "ALL_paired_Ensemble_minus_SimpleCox_95CI.csv"))
