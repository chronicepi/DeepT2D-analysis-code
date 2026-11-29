# 第35步：
#   DeepT2D = 仅用英格兰参与者训练并冻结的网络（results/32_DeepT2D/england_model），5 年风险映射 Cox(score) 只在英格兰训练集拟合
#   对比模型 = 原发表系数（不重拟合）；其风险映射同样只在英格兰训练集（对比变量完整者）拟合
#   覆盖 06_model_zoo/bundle_DeepT2D.rds、bundle_DeepSurv.rds（迁移学习脚本使用）与 12_comparators/bundle_<评分>.rds
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
source(file.path(root, "R", "10_published_scores.R"), encoding = "UTF-8")
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
SDIR <- file.path(OUTPUT_ROOT, "32_DeepT2D", "england_model", "scores")
dev <- read_csv(file.path(OUTPUT_ROOT, "32_DeepT2D", "ukb_dev_data.csv"), show_col_types = FALSE,
                col_types = cols(id = col_character(), .default = col_guess())) %>% select(id, tier1)
eng_ids <- dev$id[dev$tier1 == "train"]
ukb <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))$data
isE <- ukb$id %in% eng_ids

score_bundle <- function(name, scores, time, event, s) {
  cal <- coxph(Surv(time, event) ~ s)
  b <- list(name = name, scores = scores,
            calib_dev = list(beta = as.numeric(coef(cal)[1]), basehaz = basehaz(cal, centered = FALSE)[, c("time", "hazard")]),
            training_cindex = calc_cindex(time, event, s), development = "England (UK Biobank tier1 train)")
  class(b) <- c("t2d9_score_bundle", class(b)); b
}

# DeepT2D（英格兰）
sc <- setNames(lapply(ALL_COHORTS, function(nm) read_csv(file.path(SDIR, paste0(nm, "_scores.csv")), show_col_types = FALSE,
                                                         col_types = cols(id = col_character(), score = col_double()))), ALL_COHORTS)
s_e <- sc$UKB$score[match(ukb$id[isE], sc$UKB$id)]
b <- score_bundle("DeepT2D", sc, ukb$diabetes_survival_time[isE], ukb$diabetes_event[isE], s_e)
saveRDS(b, file.path(ZOO_DIR, "bundle_DeepT2D.rds"))
b$name <- "DeepSurv"; saveRDS(b, file.path(ZOO_DIR, "bundle_DeepSurv.rds"))
message(sprintf("DeepT2D（英格兰）：训练 n=%d，beta=%.3f，5 年基线累积风险 %.5f", sum(isE), b$calib_dev$beta, basehaz_at(b$calib_dev$basehaz, 5)))

# 原发表系数的对比模型
ud <- prepare_comparator_data(ukb, load_comparator_covariates("UKB"), COHORT_AVAIL$UKB)
ud <- ud %>% filter(if_all(all_of(intersect(COHORT_AVAIL$UKB, names(ud))), ~ !is.na(.x)))
ps_ukb <- published_scores(ud, "UKB"); iE <- ud$id %in% eng_ids
ext <- setNames(lapply(EXTERNAL_COHORTS, function(nm) {
  d <- readRDS(file.path(CMP, paste0(nm, "_common.rds")))$data; published_scores(d, nm)
}), EXTERNAL_COHORTS)
policy <- Sys.getenv("T2D9_COMPARATOR_MODE", "published")
if (!identical(policy,"published")) stop("Only the published-coefficient policy is supported in the corrected submission")
policy_rows <- list()
for (s in COMPARATORS) {
  p <- paste0(s, "_published")
  scores <- c(list(UKB = data.frame(id = ud$id, score = ps_ukb[[p]])),
              lapply(ext, function(x) data.frame(id = x$id, score = x[[p]])))
  bb <- score_bundle(s, scores, ud$diabetes_survival_time[iE], ud$diabetes_event[iE], ps_ukb[[p]][iE])
  bb$coefficients <- "published"
  saveRDS(bb, file.path(CMP, paste0("bundle_", s, "_published.rds")))
  saveRDS(bb, file.path(CMP, paste0("bundle_", s, ".rds")))
  policy_rows[[s]] <- data.frame(Model=s, Frozen_analysis="Published coefficients; England score-to-risk mapping",
    Local_updating_input="Published coefficients", Policy=policy)
  message(sprintf("%s（原发表系数）：英格兰 C=%.3f", s, bb$training_cindex))
}

write_csv(bind_rows(policy_rows), file.path(CMP,"selected_comparator_policy.csv"))
