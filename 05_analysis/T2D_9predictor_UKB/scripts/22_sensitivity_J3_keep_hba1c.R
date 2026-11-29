# 敏感性分析 J3：四个调查队列（CHNS、CHARLS、HRS、ELSA）保留基线 HbA1c ≥6.5% 者，重做主要比较
#   阶段 1（T2D9_J3_STAGE=build）：构建队列、共同样本并导出预测变量 CSV（随后用 deept2d.py score 打分）
#   阶段 2（T2D9_J3_STAGE=run）：读取 DeepT2D 分数，经典评分用已冻结的拟合对象打分，交叉拟合比较
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
source(file.path(root, "R", "10_published_scores.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "21_sensitivity_J3_keep_hba1c")
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
dir.create(file.path(OUT, "predictor_csv"), recursive = TRUE, showWarnings = FALSE)
J3_COHORTS <- c(CHNS = "CHNS_2009", CHARLS = "CHARLS_2011", HRS = "HRS_2016", ELSA = "ELSA_2008")
stage <- Sys.getenv("T2D9_J3_STAGE", "build")

if (stage == "build") {
  for (pkg in names(J3_COHORTS)) {
    nm <- J3_COHORTS[[pkg]]
    co <- load_package_cohort(pkg, exclude_hba1c_ge_6_5 = FALSE)
    avail <- COHORT_AVAIL[[nm]]
    d <- prepare_comparator_data(co$data, load_comparator_covariates(nm), avail)
    d <- d %>% filter(if_all(all_of(intersect(avail, names(d))), ~ !is.na(.x)))
    saveRDS(list(data = d, audit = co$audit, name = nm), file.path(OUT, paste0(nm, "_common.rds")))
    write_csv(data.frame(id = d$id, d[, PREDICTORS]), file.path(OUT, "predictor_csv", paste0(nm, ".csv")))
    message(sprintf("[%s] 保留 HbA1c≥6.5%% 后共同样本 %d 人，事件 %d（其中 HbA1c≥6.5%% %d 人）", nm, nrow(d),
                    sum(d$diabetes_event), sum(d$glycated_haemoglobin >= 6.5)))
  }
} else {
  deepsurv0 <- readRDS(file.path(ZOO_DIR, "bundle_DeepT2D.rds"))
  rows <- list()
  for (nm in J3_COHORTS) {
    co <- readRDS(file.path(OUT, paste0(nm, "_common.rds")))
    tf <- topics6_features(co$data)
    for (v in names(tf)) co$data[[v]] <- tf[[v]]
    ds <- deepsurv0
    ds$scores[[nm]] <- read_csv(file.path(OUT, "deept2d_scores", paste0(nm, "_scores.csv")), show_col_types = FALSE,
                                col_types = cols(id = col_character(), .default = col_double()))
    ds$components[[nm]] <- ds$scores[[nm]]
    comps <- lapply(COMPARATORS, function(sc) {
      b <- readRDS(file.path(CMP, paste0("bundle_", sc, ".rds")))
      b$scores[[nm]] <- data.frame(id = co$data$id, score = published_scores(co$data, nm)[[paste0(sc, "_published")]])
      b
    })
    names(comps) <- COMPARATORS
    inputs <- build_method_inputs(co, ds, comps)
    cf <- crossfit_all_methods(co, inputs)
    rows[[nm]] <- evaluate_comparison(cf, nm, env_int("T2D9_N_COMPARISON_BOOT", 500L), output_dir = file.path(OUT, nm))
    message("== J3 完成：", nm)
  }
  res <- bind_rows(rows)
  write_csv(res, file.path(OUT, "ALL_comparison_metrics_with_95CI.csv"))
  options(width = 200)
  print(res %>% filter(Metric == "C_index", (Method == "DeepT2D" & Strategy == "S7") | Strategy == "S2") %>%
          mutate(v = sprintf("%.3f", Estimate), k = paste(Method, Strategy, sep = "|")) %>% select(Cohort, N, Events, k, v) %>%
          tidyr::pivot_wider(names_from = k, values_from = v), width = Inf)
}
