# 第9步：跨人群迁移策略比较（冻结 / 重校准 / 目标单独 / CoxTL-naive / CoxRTL），
# 各外部队列内 5 折交叉拟合；灵活模型（DeepSurv、XGBoost）做重校准对照。
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "09_transfer_learning")

simple <- readRDS(file.path(DIRS$development, "simplecox_bundle_UKB_9predictor.rds"))
ukb <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))$data
#源数据只用英格兰训练集（与唯一模型的开发数据一致）
dev_ids <- read_csv(file.path(OUTPUT_ROOT, "32_DeepT2D", "ukb_dev_data.csv"), show_col_types = FALSE,
                    col_types = cols(id = col_character(), .default = col_guess())) %>% filter(tier1 == "train") %>% pull(id)
ukb <- ukb[ukb$id %in% dev_ids, ]
flex <- list()
for (m in c("DeepSurv")) {
  f <- file.path(ZOO_DIR, paste0("bundle_", m, ".rds"))
  if (file.exists(f)) flex[[m]] <- readRDS(f)
}
todo <- Sys.getenv("T2D9_COHORTS", unset = "")
todo <- if (nzchar(todo)) strsplit(todo, ",")[[1]] else EXTERNAL_COHORTS
N_TRANSFER_BOOT <- env_int("T2D9_N_TRANSFER_BOOT", 200L)

res <- list()
for (nm in todo) {
  message("== 迁移学习：", nm)
  co <- readRDS(file.path(DIRS$cohorts, paste0(nm, ".rds")))
  res[[nm]] <- transfer_crossfit(co, ukb, simple, file.path(OUT, nm), flex_bundles = flex, n_boot = N_TRANSFER_BOOT)
}
write_csv(bind_rows(lapply(res, `[[`, "ci")), file.path(OUT, "ALL_transfer_metrics_with_95CI.csv"))
write_csv(bind_rows(lapply(names(res), function(n) mutate(res[[n]]$fold_info, Cohort = n, .before = 1))),
          file.path(OUT, "ALL_CoxRTL_transferability.csv"))
write_csv(bind_rows(lapply(res, `[[`, "within_fold_c")), file.path(OUT, "ALL_within_fold_cindex.csv"))
