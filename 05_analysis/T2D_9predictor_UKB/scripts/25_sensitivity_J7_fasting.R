# 敏感性分析 J7：外部队列限于空腹采血者（CHARLS：W1 血样空腹标记；HRS：2016 静脉血空腹回答；
# ELSA：W4 空腹采血资格——只是资格而非实际空腹）；CHNS 无空腹信息、DFTJ 体检按规程空腹，不做限制
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "24_sensitivity_J7_fasting")
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
pkg <- PATHS$package_dir
fasting_ids <- list(
  CHARLS_2011 = with(readRDS(file.path(pkg, "CHARLS", "extended_baseline.rds")), participant_id[charls_w1_fasting %in% 1]),
  HRS_2016 = with(readRDS(file.path(pkg, "HRS", "extended_baseline.rds")), participant_id[vbs16_fasting_yes %in% TRUE]),
  ELSA_2008 = with(readRDS(file.path(pkg, "ELSA", "extended_baseline.rds")), participant_id[elsa_w4_fasting_sample_eligible %in% 1])
)
deepsurv <- readRDS(file.path(ZOO_DIR, "bundle_DeepT2D.rds"))
comparators <- setNames(lapply(COMPARATORS, function(s) readRDS(file.path(CMP, paste0("bundle_", s, ".rds")))), COMPARATORS)
rows <- list()
for (nm in names(fasting_ids)) {
  co <- readRDS(file.path(CMP, paste0(nm, "_common.rds")))
  n0 <- nrow(co$data)
  co$data <- co$data[co$data$id %in% fasting_ids[[nm]], ]
  message(sprintf("[%s] 空腹样本 %d/%d 人，事件 %d", nm, nrow(co$data), n0, sum(co$data$diabetes_event)))
  inputs <- build_method_inputs(co, deepsurv, comparators)
  cf <- crossfit_all_methods(co, inputs)
  rows[[nm]] <- evaluate_comparison(cf, nm, env_int("T2D9_N_COMPARISON_BOOT", 500L), output_dir = file.path(OUT, nm))
}
res <- bind_rows(rows)
write_csv(res, file.path(OUT, "ALL_comparison_metrics_with_95CI.csv"))
options(width = 200)
print(res %>% filter(Metric == "C_index", (Method == "DeepT2D" & Strategy %in% c("S0", "S7")) | Strategy == "S2") %>%
        mutate(v = sprintf("%.3f", Estimate), k = paste(Method, Strategy, sep = "|")) %>% select(Cohort, N, Events, k, v) %>%
        tidyr::pivot_wider(names_from = k, values_from = v), width = Inf)
