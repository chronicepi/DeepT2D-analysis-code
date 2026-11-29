# 第14步：主要比较——本框架（DeepSurv+S7）vs 经典评分与 Simple Cox，各外部队列共同样本上交叉拟合
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
# 敏感性分析：T2D9_MAIN_TAG 指定输出子目录；T2D9_AGE_MIN 限定年龄；T2D9_HORIZON 改预测时点
OUT <- file.path(OUTPUT_ROOT, paste0("13_main_comparison", Sys.getenv("T2D9_MAIN_TAG", "")))
AGE_MIN <- as.numeric(Sys.getenv("T2D9_AGE_MIN", "0"))
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
deepsurv <- readRDS(file.path(ZOO_DIR, "bundle_DeepT2D.rds"))
comparators <- setNames(lapply(COMPARATORS, function(s) readRDS(file.path(CMP, paste0("bundle_", s, ".rds")))), COMPARATORS)
N_BOOT <- env_int("T2D9_N_COMPARISON_BOOT", 1000L)
todo <- Sys.getenv("T2D9_COHORTS", unset = "")
todo <- if (nzchar(todo)) strsplit(todo, ",")[[1]] else EXTERNAL_COHORTS
for (nm in todo) {
  co <- readRDS(file.path(CMP, paste0(nm, "_common.rds")))
  if (AGE_MIN > 0) co$data <- co$data[co$data$age >= AGE_MIN, ]
  message(sprintf("== [%s] 交叉拟合 %d 方法 × 4 策略（n=%d, 事件=%d）", nm, length(comparators) + 1L, nrow(co$data), sum(co$data$diabetes_event)))
  inputs <- build_method_inputs(co, deepsurv, comparators)
  cf <- crossfit_all_methods(co, inputs)
  message(sprintf("== [%s] bootstrap %d 次", nm, N_BOOT))
  res <- evaluate_comparison(cf, nm, N_BOOT, output_dir = file.path(OUT, nm))
  write_published_policy(file.path(OUT,nm))
}
fs <- file.path(OUT, EXTERNAL_COHORTS, "comparison_metrics_with_95CI.csv")
write_csv(bind_rows(lapply(fs[file.exists(fs)], read_csv, show_col_types = FALSE)), file.path(OUT, "ALL_comparison_metrics_with_95CI.csv"))
