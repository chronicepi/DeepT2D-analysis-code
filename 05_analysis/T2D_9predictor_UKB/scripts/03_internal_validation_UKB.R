# 第3步：UKB 内部验证
#   Simple Cox：完整重拟合 bootstrap（默认200次）乐观度校正
#   Ensemble：默认10次分层70/30重复划分（每次训练集内重新调参）；
#             设 T2D9_ENSEMBLE_INTERNAL_METHOD=bootstrap 改为完整重拟合 bootstrap
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")

df <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))$data
simple <- readRDS(file.path(DIRS$development, "simplecox_bundle_UKB_9predictor.rds"))
ens <- readRDS(file.path(DIRS$development, "ensemble_bundle_UKB_9predictor.rds"))

message("== Simple Cox bootstrap 内部验证：", N_SIMPLE_INTERNAL_BOOT, " 次")
iv_simple <- internal_bootstrap_validate("SimpleCox", df, simple, N_SIMPLE_INTERNAL_BOOT,
                                         file.path(DIRS$internal, "SimpleCox_bootstrap"))
print(iv_simple$summary)

message("== Ensemble 内部验证：", ENSEMBLE_INTERNAL_METHOD, "，", N_ENSEMBLE_INTERNAL, " 次")
# Ensemble 每个任务内存占用较大，限制并行数
ens_workers <- min(WORKERS, env_int("T2D9_ENSEMBLE_WORKERS", 5L))
iv_ens <- if (ENSEMBLE_INTERNAL_METHOD == "bootstrap") {
  internal_bootstrap_validate("Ensemble", df, ens, N_ENSEMBLE_INTERNAL,
                              file.path(DIRS$internal, "Ensemble_bootstrap"), workers = ens_workers)
} else {
  internal_split_validate("Ensemble", df, N_ENSEMBLE_INTERNAL,
                          file.path(DIRS$internal, "Ensemble_split"), workers = ens_workers)
}
print(iv_ens$summary)

# Simple Cox 也做同样的重复划分，便于与 Ensemble 同口径比较
iv_simple_split <- internal_split_validate("SimpleCox", df, N_ENSEMBLE_INTERNAL,
                                           file.path(DIRS$internal, "SimpleCox_split"))
write_csv(data.frame(
  Model = c("SimpleCox", "Ensemble", "SimpleCox"),
  Method = c(iv_simple$method, iv_ens$method, iv_simple_split$method)
), file.path(DIRS$internal, "internal_validation_methods.csv"))
