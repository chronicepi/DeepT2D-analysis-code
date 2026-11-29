# 第21步：3R 更新系数解读（DeepT2D 形状函数由 deept2d.py shapes 直接输出，不再需要 ALE）
#   在各外部队列的完整共同样本上拟合 3R（DeepT2D 分数斜率 + 弹性网校正 δ），
#       报告分数斜率与每个变量的校正量（每 SD 的对数风险变化），说明哪些效应与 UKB 不同
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "20_interpretation")
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
deept2d <- readRDS(file.path(ZOO_DIR, "bundle_DeepT2D.rds"))

rows <- list()
for (nm in EXTERNAL_COHORTS) {
  co <- readRDS(file.path(CMP, paste0(nm, "_common.rds")))
  d <- co$data; attr(d, "cohort_name") <- nm
  s <- model_score(deept2d, d)
  X <- if (REFINE_MODE == "components") scale(component_matrix(deept2d, d)) else scale(as.matrix(d[, PREDICTORS]))   # 每 SD 的校正量
  y <- Surv(d$diabetes_survival_time, d$diabetes_event)
  set.seed(SEED)
  cv <- suppressWarnings(glmnet::cv.glmnet(cbind(score = s, X), y, family = "cox", alpha = EN_ALPHA_TRANSFER, nfolds = 5,
                                           type.measure = "C", penalty.factor = c(0, rep(1, ncol(X)))))
  cf <- as.numeric(coef(cv, s = "lambda.min"))
  rows[[nm]] <- data.frame(Cohort = nm, Term = c("DeepT2D score (slope)", colnames(X)), Coefficient = cf)
}
s7 <- bind_rows(rows)
write_csv(s7, file.path(OUT, "S7_update_coefficients_full_cohort.csv"))
options(width = 200)
print(s7 %>% mutate(Coefficient = round(Coefficient, 3)) %>% tidyr::pivot_wider(names_from = Cohort, values_from = Coefficient))
