# 第1步：构建 UKB 开发队列和全部外部验证队列，输出审计表与 Table 1
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")

message("== 构建 UKB 开发队列")
ukb <- load_ukb_cohort()
saveRDS(ukb, file.path(DIRS$cohorts, "UKB.rds"))

cohorts <- list()
for (nm in EXTERNAL_COHORTS) {
  message("== 构建外部队列 ", nm)
  cohorts[[nm]] <- load_external_cohort(nm)
  saveRDS(cohorts[[nm]], file.path(DIRS$cohorts, paste0(nm, ".rds")))
}

audit_long <- function(x) {
  a <- x$audit
  data.frame(cohort = x$name, item = names(a), value = vapply(a, function(v) as.character(v[1]), character(1)))
}
write_csv(bind_rows(lapply(c(list(UKB = ukb), cohorts), audit_long)), file.path(DIRS$cohorts, "cohort_audit_long.csv"))

# ------------------------------ Table 1 -------------------------------------
fmt_mean_sd <- function(x, d = 1) sprintf(paste0("%.", d, "f (%.", d, "f)"), mean(x), sd(x))
fmt_med_iqr <- function(x, d = 2) {
  q <- quantile(x, c(.5, .25, .75), names = FALSE)
  sprintf(paste0("%.", d, "f (%.", d, "f, %.", d, "f)"), q[1], q[2], q[3])
}
table1_column <- function(x) {
  d <- x$data
  t0 <- if (x$name == "UKB") HORIZON_YEARS else choose_eval_horizon(d$diabetes_survival_time, d$diabetes_event)
  c(
    "Role" = if (x$name == "UKB") "development" else COHORT_ROLE[[x$name]],
    "Participants, n" = format(nrow(d), big.mark = ","),
    "Incident diabetes (any follow-up), n (%)" = sprintf("%s (%.1f)", format(sum(d$diabetes_event), big.mark = ","), 100 * mean(d$diabetes_event)),
    "Onset date" = if (x$name == "UKB") "exact (first occurrence)" else "interval midpoint",
    "Evaluation horizon, years" = sprintf("%.1f", t0),
    "Events by horizon, n" = format(sum(d$diabetes_event == 1 & d$diabetes_survival_time <= t0), big.mark = ","),
    "Observed risk at horizon (KM), %" = sprintf("%.1f", 100 * km_risk(d$diabetes_survival_time, d$diabetes_event, t0)),
    "Follow-up, years, median (IQR)" = fmt_med_iqr(d$diabetes_survival_time, 1),
    "Age, years, mean (SD)" = fmt_mean_sd(d$age),
    "Men, n (%)" = sprintf("%s (%.1f)", format(sum(d$sex_numeric == 1), big.mark = ","), 100 * mean(d$sex_numeric == 1)),
    "HbA1c, %, median (IQR)" = fmt_med_iqr(d$glycated_haemoglobin, 1),
    "Glucose, mmol/L, median (IQR)" = fmt_med_iqr(d$glucose),
    "HDL cholesterol, mmol/L, median (IQR)" = fmt_med_iqr(d$hdl_cholesterol),
    "Triglycerides, mmol/L, median (IQR)" = fmt_med_iqr(d$triglycerides),
    "White blood cell count, 10^9/L, median (IQR)" = fmt_med_iqr(d$wbc),
    "BMI, kg/m^2, mean (SD)" = fmt_mean_sd(d$BMI),
    "Waist circumference, cm, mean (SD)" = fmt_mean_sd(d$waist)
  )
}
all_c <- c(list(UKB = ukb), cohorts)
tab1 <- data.frame(Characteristic = names(table1_column(ukb)), check.names = FALSE)
for (nm in names(all_c)) tab1[[nm]] <- unname(table1_column(all_c[[nm]]))
write_csv(tab1, file.path(DIRS$cohorts, "Table1_cohort_characteristics.csv"))
print(tab1, right = FALSE)
message("队列构建完成：", DIRS$cohorts)
