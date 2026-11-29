# 第8步：全部候选模型的外部验证（主分析：中点；敏感性：区间删失）
#   模型：Simple Cox、原 Ensemble，以及第7步冻结的样条交互 Cox、XGBoost-Cox、DeepSurv、CoxSE、Super Learner
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
OUT_MID <- file.path(OUTPUT_ROOT, "07_external_zoo_midpoint")
OUT_INT <- file.path(OUTPUT_ROOT, "08_external_zoo_interval")

bundles <- list(
  SimpleCox = readRDS(file.path(DIRS$development, "simplecox_bundle_UKB_9predictor.rds")),
  Ensemble = readRDS(file.path(DIRS$development, "ensemble_bundle_UKB_9predictor.rds"))
)
for (f in list.files(ZOO_DIR, pattern = "^bundle_.*\\.rds$", full.names = TRUE)) {
  bundles[[sub("^bundle_(.*)\\.rds$", "\\1", basename(f))]] <- readRDS(f)
}
message("外部验证模型：", paste(names(bundles), collapse = ", "))
todo <- Sys.getenv("T2D9_COHORTS", unset = "")
todo <- if (nzchar(todo)) strsplit(todo, ",")[[1]] else EXTERNAL_COHORTS

mid <- list(); int <- list()
for (nm in todo) {
  co <- readRDS(file.path(DIRS$cohorts, paste0(nm, ".rds")))
  message(sprintf("== [%s] 中点法，bootstrap=%d", nm, N_EXTERNAL_BOOT))
  mid[[nm]] <- external_validate_midpoint(co, bundles, file.path(OUT_MID, nm))
  message(sprintf("== [%s] 区间删失，bootstrap=%d", nm, N_INTERVAL_BOOT))
  int[[nm]] <- external_validate_interval(co, bundles, file.path(OUT_INT, nm))
}
# 合并时读取所有已完成队列的结果文件（支持分批运行）
combine <- function(dir, file) {
  fs <- file.path(dir, EXTERNAL_COHORTS, file)
  bind_rows(lapply(fs[file.exists(fs)], read_csv, show_col_types = FALSE))
}
for (d in c(OUT_MID, OUT_INT)) {
  write_csv(combine(d, "metrics_with_95CI.csv"), file.path(d, "ALL_metrics_with_95CI.csv"))
  write_csv(combine(d, "paired_vs_SimpleCox_95CI.csv"), file.path(d, "ALL_paired_vs_SimpleCox_95CI.csv"))
}
