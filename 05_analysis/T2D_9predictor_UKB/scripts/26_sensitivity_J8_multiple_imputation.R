# 敏感性分析 J8：DFTJ 2013 多重插补（其余外部队列的 9 变量在数据包中已要求完整，对比变量缺失 <3%）
#   阶段 build：全部合格者（不做完整病例限制）+ 对比变量，mice 5 次插补（PMM / logistic / 多分类），
#               插补模型含结局指示与 Nelson–Aalen 累积风险；导出 5 份预测变量 CSV 供 DeepT2D 打分
#   阶段 run：每份插补数据做主要比较（交叉拟合 + bootstrap），按 Rubin 规则合并
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
source(file.path(root, "R", "10_published_scores.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(mice))
OUT <- file.path(OUTPUT_ROOT, "25_sensitivity_J8_multiple_imputation")
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
dir.create(file.path(OUT, "predictor_csv"), recursive = TRUE, showWarnings = FALSE)
M <- 5L
stage <- Sys.getenv("T2D9_J8_STAGE", "build")
nm <- "DFTJ_2013"

if (stage == "build") {
  # 暂时替换完整病例定稿函数：只要求时间、结局、年龄、性别有效
  finalize_strict <- finalize_analysis_cohort
  finalize_analysis_cohort <- function(df, cohort_name, horizon_years = HORIZON_YEARS, ...) {
    df <- clean_common_values(df)
    df <- df %>% filter(is.finite(age), sex_numeric %in% c(0, 1), is.finite(diabetes_survival_time),
                        diabetes_survival_time > 0, diabetes_event %in% c(0L, 1L))
    df$id <- as.character(df$id); df$diabetes_event <- as.integer(df$diabetes_event)
    list(data = df, audit = data.frame(cohort = cohort_name, analysis_n = nrow(df), events = sum(df$diabetes_event)), name = cohort_name)
  }
  co <- load_dftj2013_cohort()
  finalize_analysis_cohort <- finalize_strict
  avail <- COHORT_AVAIL[[nm]]
  d <- prepare_comparator_data(co$data, load_comparator_covariates(nm), avail)
  d$cumhaz <- mice::nelsonaalen(d, diabetes_survival_time, diabetes_event)
  imp_vars <- c(PREDICTORS, "SBP", "height", "smoking", "parent_binary", "family_cat3", "treated_hypertension", "baseline_cvd")
  dat <- d[, c(imp_vars, "diabetes_event", "cumhaz")]
  dat$smoking <- factor(dat$smoking); dat$family_cat3 <- factor(dat$family_cat3)
  for (v in c("parent_binary", "treated_hypertension", "baseline_cvd")) dat[[v]] <- factor(dat[[v]])
  miss <- vapply(imp_vars, function(v) sum(is.na(dat[[v]])), numeric(1))
  write_csv(data.frame(Variable = names(miss), Missing = miss, Percent = round(100 * miss / nrow(dat), 1)), file.path(OUT, "missingness.csv"))
  print(data.frame(Missing = miss, Pct = round(100 * miss / nrow(dat), 1)))
  meth <- make.method(dat); meth[c("diabetes_event", "cumhaz", "age", "sex_numeric")] <- ""
  set.seed(SEED)
  imp <- mice(dat, m = M, method = meth, maxit = 10, printFlag = FALSE)
  saveRDS(imp, file.path(OUT, "mice_object.rds"))
  for (k in seq_len(M)) {
    ci <- complete(imp, k)
    dd <- d
    for (v in imp_vars) dd[[v]] <- if (is.factor(ci[[v]])) as.numeric(as.character(ci[[v]])) else ci[[v]]
    cov <- dd[, c("id", intersect(avail, names(dd)))]
    base <- dd[, setdiff(names(co$data), character(0))]
    dk <- prepare_comparator_data(co$data %>% select(-all_of(PREDICTORS)) %>% left_join(dd[, c("id", PREDICTORS)], by = "id"),
                                  cov, avail)
    saveRDS(list(data = dk, name = nm), file.path(OUT, sprintf("imp%d.rds", k)))
    write_csv(data.frame(id = dk$id, dk[, PREDICTORS]), file.path(OUT, "predictor_csv", sprintf("imp%d.csv", k)))
  }
  message(sprintf("插补完成：%d 人（完整病例共同样本为 16,539），事件 %d", nrow(d), sum(d$diabetes_event)))
} else {
  deepsurv0 <- readRDS(file.path(ZOO_DIR, "bundle_DeepT2D.rds"))
  res <- list()
  for (k in seq_len(M)) {
    co <- readRDS(file.path(OUT, sprintf("imp%d.rds", k)))
    tf <- topics6_features(co$data)
    for (v in names(tf)) co$data[[v]] <- tf[[v]]
    ds <- deepsurv0
    ds$scores[[nm]] <- read_csv(file.path(OUT, "deept2d_scores", sprintf("imp%d_scores.csv", k)), show_col_types = FALSE,
                                col_types = cols(id = col_character(), .default = col_double()))
    ds$components[[nm]] <- ds$scores[[nm]]
    comps <- lapply(COMPARATORS, function(sc) {
      b <- readRDS(file.path(CMP, paste0("bundle_", sc, ".rds")))
      b$scores[[nm]] <- data.frame(id = co$data$id, score = published_scores(co$data, nm)[[paste0(sc, "_published")]])
      b
    })
    names(comps) <- COMPARATORS
    cf <- crossfit_all_methods(co, build_method_inputs(co, ds, comps))
    res[[k]] <- evaluate_comparison(cf, nm, env_int("T2D9_N_COMPARISON_BOOT", 200L)) %>% mutate(Imputation = k)
    message("== 插补数据集 ", k, " 完成")
  }
  all <- bind_rows(res)
  write_csv(all, file.path(OUT, "per_imputation_metrics.csv"))
  # Rubin 规则：合并估计 = 均值；总方差 = 组内方差均值 + (1 + 1/M) × 组间方差
  pooled <- all %>% group_by(Method, Strategy, Metric) %>%
    summarise(Qbar = mean(Estimate), W = mean(SE^2, na.rm = TRUE), B = var(Estimate), .groups = "drop") %>%
    mutate(T = W + (1 + 1 / M) * B, SE = sqrt(T), Lower_95 = Qbar - 1.96 * SE, Upper_95 = Qbar + 1.96 * SE)
  write_csv(pooled, file.path(OUT, "rubin_pooled_metrics.csv"))
  options(width = 200)
  print(pooled %>% filter(Metric %in% c("C_index", "Diff_vs_reference_C_index"), (Method == "DeepT2D" & Strategy == "S7") | Strategy == "S2") %>%
          mutate(v = sprintf("%.3f (%.3f to %.3f)", Qbar, Lower_95, Upper_95)) %>% select(Metric, Method, Strategy, v) %>%
          tidyr::pivot_wider(names_from = Metric, values_from = v))
}
