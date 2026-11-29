# 第7步：把模型比较中的候选方法在完整 UKB 上重拟合并冻结，统一成分数表 bundle
#   需先运行：benchmark/bench_00–03（模型比较）与 final_neural.py（DeepSurv、CoxSE）
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
dir.create(ZOO_DIR, recursive = TRUE, showWarnings = FALSE)
BENCH_DIR <- file.path(OUTPUT_ROOT, "model_benchmark")

cohorts <- load_all_cohorts()
bundles <- list()

message("== 样条 + 两两交互 Cox")
bundles$SplineIntCox <- build_spline_int_cox(cohorts)

message("== XGBoost-Cox（超参数与轮数取自模型比较在 B 集的早停结果）")
xi <- readRDS(file.path(BENCH_DIR, "scores", "xgb_cox_info.rds"))
p <- xi$params; p$nthread <- WORKERS
bundles$XGBoostCox <- build_xgb_cox(cohorts, p, nrounds = xi$best_iteration)

for (m in c(DeepSurv = "deepsurv", CoxSE = "coxse")) {
  d <- file.path(ZOO_DIR, m)
  if (!file.exists(file.path(d, "UKB_scores.csv"))) { message("跳过 ", m, "（未找到最终模型分数）"); next }
  message("== 读取 ", m, " 分数")
  nm <- names(which(c(DeepSurv = "deepsurv", CoxSE = "coxse") == m))
  bundles[[nm]] <- make_score_bundle(nm, read_python_scores(nm, d), cohorts$UKB$data)
}

sw <- read_csv(file.path(BENCH_DIR, "stacking_weights.csv"), show_col_types = FALSE) %>% filter(stack == "superlearner_brier")
name_map <- c(simplecox = "SimpleCox", cox_spline_int = "SplineIntCox", xgb_cox = "XGBoostCox", deepsurv = "DeepSurv", coxse = "CoxSE")
w <- setNames(sw$weight, name_map[sw$model])
simple <- readRDS(file.path(DIRS$development, "simplecox_bundle_UKB_9predictor.rds"))
available <- c(bundles, list(SimpleCox = simple))
if (!all(names(w) %in% names(available))) {
  message("Super Learner 中缺少：", paste(setdiff(names(w), names(available)), collapse = ", "), "，权重在可用模型内重新归一化")
}
message("== Super Learner（权重：", paste(sprintf("%s=%.2f", names(w), w), collapse = ", "), "）")
bundles$SuperLearner <- build_superlearner(available, w, cohorts)

for (nm in names(bundles)) saveRDS(bundles[[nm]], file.path(ZOO_DIR, paste0("bundle_", nm, ".rds")))
write_csv(data.frame(Model = names(bundles),
                     UKB_apparent_C = vapply(bundles, function(b) b$training_cindex, numeric(1))),
          file.path(ZOO_DIR, "zoo_UKB_apparent_cindex.csv"))
print(vapply(bundles, function(b) b$training_cindex, numeric(1)))
