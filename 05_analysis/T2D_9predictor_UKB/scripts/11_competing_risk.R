# 第11步：死亡竞争风险对外部校准的影响（只有 DFTJ 2013、CHARLS 2011、CHARLS 2015 有死亡日期）
#
# 主分析把死亡当作删失，观察风险用 1−KM，它估计的是“假如无人死亡”的净风险，老年队列中
# 会高于真实可观察到的累积发生率。这里用 Aalen–Johansen 估计糖尿病的累积发生率函数（CIF），
# 死亡为竞争事件，并重新计算各冻结模型的 O/E。
# 近似：自报队列中最后一次阴性访谈后死亡、且无后续访谈者，按“死亡前未发病”处理。
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "11_competing_risk")
dir.create(OUT, showWarnings = FALSE)

death_dates <- function(cohort_name) {
  switch(
    cohort_name,
    DFTJ_2013 = read_csv(file.path(PATHS$dftj2013_dir, "deaths.csv"), show_col_types = FALSE) %>%
      transmute(key = clean_dftj_id(A_GRYBH), death_date = parse_date_flexible(death_date)),
    CHARLS_2015 = read_csv(file.path(PATHS$charls2015_dir, "survival.csv"), show_col_types = FALSE) %>%
      transmute(key = clean_charls_id(ID), death_date = parse_date_flexible(death_date)),
    CHARLS_2011 = read_csv(file.path(DFTJ_CODE_DATA, "CHARLS2011_data", "CHARLS_survival_status1.csv"), show_col_types = FALSE) %>%
      transmute(key = clean_charls_id(ID), death_date = parse_date_flexible(death_date)),
    NULL
  ) %>% filter(!is.na(key)) %>% group_by(key) %>% summarise(death_date = min_date_or_na(death_date), .groups = "drop")
}

aj_cif <- function(time, status, t0) {
  fit <- survfit(Surv(time, factor(status, levels = 0:2)) ~ 1)
  s <- summary(fit, times = t0, extend = TRUE)
  j <- which(colnames(s$pstate) == "1")
  as.numeric(s$pstate[, j])
}

bundles <- list(
  SimpleCox = readRDS(file.path(DIRS$development, "simplecox_bundle_UKB_9predictor.rds")),
  Ensemble = readRDS(file.path(DIRS$development, "ensemble_bundle_UKB_9predictor.rds"))
)
for (f in list.files(ZOO_DIR, pattern = "^bundle_.*\\.rds$", full.names = TRUE)) {
  bundles[[sub("^bundle_(.*)\\.rds$", "\\1", basename(f))]] <- readRDS(f)
}

rows <- list()
for (nm in c("DFTJ_2013", "CHARLS_2011", "CHARLS_2015")) {
  co <- readRDS(file.path(DIRS$cohorts, paste0(nm, ".rds")))
  df <- with_cohort_attr(co)
  key <- if (nm == "DFTJ_2013") clean_dftj_id(df$id) else clean_charls_id(df$id)
  dd <- death_dates(nm)
  death <- dd$death_date[match(key, dd$key)]
  t_death <- years_between(df$baseline_date, death)
  time <- df$diabetes_survival_time; event <- df$diabetes_event
  # 未发病且死亡发生在基线之后：死亡时间作为竞争事件时间（DFTJ 中死亡本身就是随访终点）
  is_death <- event == 0L & is.finite(t_death) & t_death > 0 & t_death >= time - 1 / 365.25
  status <- ifelse(event == 1L, 1L, ifelse(is_death, 2L, 0L))
  time_cr <- ifelse(status == 2L, pmax(t_death, time), time)
  t0 <- choose_eval_horizon(time, event)
  km <- km_risk(time, event, t0)
  cif <- aj_cif(time_cr, status, t0)
  for (m in names(bundles)) {
    b <- bundles[[m]]
    r <- risk_from_mapping(model_score(b, df), b$calib_dev$beta, b$calib_dev$basehaz, t0)
    rows[[length(rows) + 1]] <- data.frame(
      Cohort = nm, Horizon_years = t0, N = nrow(df), Diabetes_events = sum(status == 1L),
      Deaths_without_diabetes = sum(status == 2L),
      Deaths_by_horizon = sum(status == 2L & time_cr <= t0),
      Observed_1minusKM = km, Observed_AalenJohansen_CIF = cif,
      Model = m, Mean_predicted = mean(r),
      OE_KM = km / mean(r), OE_AJ = cif / mean(r)
    )
  }
  message(sprintf("[%s] 1-KM=%.4f  AJ-CIF=%.4f  （%d 例死亡为竞争事件，其中 %d 例在 %.1f 年内）",
                  nm, km, cif, sum(status == 2L), sum(status == 2L & time_cr <= t0), t0))
}
res <- bind_rows(rows)
write_csv(res, file.path(OUT, "competing_risk_observed_vs_predicted.csv"))
print(res %>% select(Cohort, Model, Observed_1minusKM, Observed_AalenJohansen_CIF, Mean_predicted, OE_KM, OE_AJ), digits = 3)
