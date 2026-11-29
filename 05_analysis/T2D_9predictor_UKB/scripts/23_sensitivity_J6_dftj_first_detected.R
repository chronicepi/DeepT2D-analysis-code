# 敏感性分析 J6：DFTJ 2013 的发病时间改用“首次检出日期”（原项目 diabetes_first_detected.csv），
# 其余（人群、事件状态、预测、交叉拟合）与主分析相同
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "22_sensitivity_J6_dftj_first_detected")
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
co <- readRDS(file.path(CMP, "DFTJ_2013_common.rds"))
fd <- read_csv(file.path(PATHS$dftj2013_dir, "diabetes_first_detected.csv"), show_col_types = FALSE) %>%
  transmute(id = clean_dftj_id(A_GRYBH), first_detected = parse_date_flexible(first_detected_date)) %>%
  distinct(id, .keep_all = TRUE)
d <- co$data %>% left_join(fd, by = "id")
t_fd <- years_between(d$baseline_date, d$first_detected)
ok <- d$diabetes_event == 1L & is.finite(t_fd) & t_fd > 0
message(sprintf("DFTJ 事件 %d 例，其中 %d 例可用首次检出日期；中点与首次检出时间差中位数 %.2f 年",
                sum(d$diabetes_event), sum(ok), median(t_fd[ok] - d$diabetes_survival_time[ok])))
d$diabetes_survival_time[ok] <- t_fd[ok]
co$data <- d
deepsurv <- readRDS(file.path(ZOO_DIR, "bundle_DeepT2D.rds"))
comparators <- setNames(lapply(COMPARATORS, function(s) readRDS(file.path(CMP, paste0("bundle_", s, ".rds")))), COMPARATORS)
inputs <- build_method_inputs(co, deepsurv, comparators)
cf <- crossfit_all_methods(co, inputs)
res <- evaluate_comparison(cf, "DFTJ_2013_first_detected", env_int("T2D9_N_COMPARISON_BOOT", 500L), output_dir = OUT)
options(width = 200)
print(res %>% filter(Metric %in% c("C_index", "Calibration_slope", "OE_ratio"), (Method == "DeepT2D" & Strategy %in% c("S0", "S7")) | Strategy == "S2") %>%
        mutate(v = sprintf("%.3f", Estimate)) %>% select(Method, Strategy, Metric, v) %>% tidyr::pivot_wider(names_from = Metric, values_from = v))
