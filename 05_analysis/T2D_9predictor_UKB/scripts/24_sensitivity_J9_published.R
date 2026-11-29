# 敏感性分析 J9：经典评分使用原论文公布的系数，与本框架比较（外部队列共同样本，交叉拟合；UKB 测试集）
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
source(file.path(root, "R", "10_published_scores.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "23_sensitivity_J9_published")
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
dir.create(OUT, showWarnings = FALSE)
PUB <- paste0(COMPARATORS, "_published")

# UKB 共同样本：公布系数分数 → UKB 5 年风险映射（冻结），并报告 UKB 测试集 C-index
ukb <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))$data
ud <- prepare_comparator_data(ukb, load_comparator_covariates("UKB"), COHORT_AVAIL$UKB)
ud <- ud %>% filter(if_all(all_of(intersect(COHORT_AVAIL$UKB, names(ud))), ~ !is.na(.x)))
ps_ukb <- published_scores(ud, "UKB")
split <- read_csv(file.path(OUTPUT_ROOT, "model_benchmark", "ukb_benchmark_data.csv"), show_col_types = FALSE,
                  col_types = cols(id = col_character(), split = col_character(), .default = col_double())) %>% select(id, split)
isT <- ud$id %in% split$id[split$split == "T"]
write_csv(data.frame(Score = PUB, UKB_test_C_index = vapply(PUB, function(p)
  calc_cindex(ud$diabetes_survival_time[isT], ud$diabetes_event[isT], ps_ukb[[p]][isT]), numeric(1))),
  file.path(OUT, "UKB_testset_C_published.csv"))

make_pub_bundle <- function(p, scores_by_cohort) {
  s <- ps_ukb[[p]]
  cal <- coxph(Surv(ud$diabetes_survival_time, ud$diabetes_event) ~ s)
  b <- list(name = p, scores = scores_by_cohort, calib_dev = list(beta = as.numeric(coef(cal)[1]),
            basehaz = basehaz(cal, centered = FALSE)[, c("time", "hazard")]))
  class(b) <- c("t2d9_score_bundle", class(b)); b
}
deepsurv <- readRDS(file.path(ZOO_DIR, "bundle_DeepT2D.rds"))
rows <- list()
for (nm in EXTERNAL_COHORTS) {
  co <- readRDS(file.path(CMP, paste0(nm, "_common.rds")))
  ps <- published_scores(co$data, nm)
  bundles <- setNames(lapply(PUB, function(p) make_pub_bundle(p, setNames(list(data.frame(id = ps$id, score = ps[[p]])), nm))), PUB)
  inputs <- build_method_inputs(co, deepsurv, list())
  for (p in PUB) {
    d <- co$data; attr(d, "cohort_name") <- nm
    inputs[[p]] <- list(score = model_score(bundles[[p]], d), map = frozen_mapping(bundles[[p]]),
                        X = design_matrix(d, method_design_vars(sub("_published", "", p), COHORT_AVAIL[[nm]])))
  }
  cf <- crossfit_all_methods(co, inputs)
  rows[[nm]] <- evaluate_comparison(cf, nm, env_int("T2D9_N_COMPARISON_BOOT", 500L), output_dir = file.path(OUT, nm))
  message("== J9 完成：", nm)
}
res <- bind_rows(rows)
write_csv(res, file.path(OUT, "ALL_comparison_metrics_with_95CI.csv"))
options(width = 200)
print(read_csv(file.path(OUT, "UKB_testset_C_published.csv"), show_col_types = FALSE))
print(res %>% filter(Metric == "C_index", (Method == "DeepT2D" & Strategy == "S7") | Strategy == "S2") %>%
        mutate(v = sprintf("%.3f", Estimate), k = paste(Method, Strategy, sep = "|")) %>% select(Cohort, k, v) %>%
        tidyr::pivot_wider(names_from = k, values_from = v), width = Inf)
