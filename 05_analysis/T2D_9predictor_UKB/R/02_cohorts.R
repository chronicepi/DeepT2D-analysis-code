# ============================================================================
# 队列构建：UKB 开发队列 + 外部验证队列
# ============================================================================

years_between <- function(from, to) as.numeric(to - from) / 365.25

midpoint_date <- function(L, R) L + as.numeric(R - L) / 2

# 区间两端转为自基线起的年数；确切日期 L=R
make_interval_columns <- function(df) {
  df %>% mutate(
    interval_L = case_when(
      diabetes_event == 1L & onset_date_type == "exact" ~ diabetes_survival_time,
      diabetes_event == 1L ~ years_between(baseline_date, event_L_date),
      TRUE ~ diabetes_survival_time
    ),
    interval_R = case_when(
      diabetes_event == 1L & onset_date_type == "exact" ~ diabetes_survival_time,
      diabetes_event == 1L ~ years_between(baseline_date, event_R_date),
      TRUE ~ Inf
    )
  )
}

# --------------------------------- UKB --------------------------------------

load_ukb_cohort <- function(dir = PATHS$ukb_dir, study_end = UKB_STUDY_END,
                            subsample_n = UKB_SUBSAMPLE_N, seed = SEED) {
  f <- function(x) file.path(dir, x)
  need <- c("ukb_socdem.rds", "ukb_disease_outcome.rds", "ukb_onging.rds", "ukb_death.rds",
            "ukb_blood_basic.rds", "ukb_weight.rds", "ukb_diabetes_baseline_glucose.rds")
  miss <- need[!file.exists(f(need))]
  if (length(miss)) stop_bad("缺少 UKB 文件: %s", paste(miss, collapse = ", "))

  socdem <- readRDS(f("ukb_socdem.rds"))
  outcome <- readRDS(f("ukb_disease_outcome.rds"))
  ongoing <- readRDS(f("ukb_onging.rds"))
  death <- readRDS(f("ukb_death.rds"))
  blood <- readRDS(f("ukb_blood_basic.rds"))
  weight <- readRDS(f("ukb_weight.rds"))
  base_dm <- as.data.frame(readRDS(f("ukb_diabetes_baseline_glucose.rds")))

  joined <- socdem %>%
    transmute(f.eid, baseline_date = parse_date_flexible(baseline_date), age = as.numeric(age), sex) %>%
    left_join(outcome %>% transmute(f.eid, E10, E11, E12, E13, E14), by = "f.eid") %>%
    left_join(ongoing %>% transmute(f.eid, dropout_date = parse_date_flexible(dropout_date)), by = "f.eid") %>%
    left_join(death %>% transmute(f.eid, death_date = parse_date_flexible(death_date)), by = "f.eid") %>%
    left_join(blood %>% dplyr::select(f.eid, glycated_haemoglobin, glucose, hdl_cholesterol, triglycerides, wbc),
              by = "f.eid") %>%
    left_join(weight %>% dplyr::select(f.eid, BMI, waist), by = "f.eid") %>%
    left_join(base_dm %>% dplyr::select(f.eid, baseline_diabetes_flag = diabetes, fasting_time), by = "f.eid") %>%
    mutate(
      any_dm_date_on_or_before_baseline =
        coalesce(E10 <= baseline_date, FALSE) | coalesce(E11 <= baseline_date, FALSE) |
        coalesce(E12 <= baseline_date, FALSE) | coalesce(E13 <= baseline_date, FALSE) |
        coalesce(E14 <= baseline_date, FALSE),
      baseline_negative = coalesce(baseline_diabetes_flag == 0, FALSE) & !any_dm_date_on_or_before_baseline,
      followup_end = pmin(death_date, dropout_date, study_end, na.rm = TRUE),
      diabetes_event = as.integer(baseline_negative & !is.na(E11) & E11 > baseline_date & E11 <= followup_end),
      time_end = if_else(diabetes_event == 1L, E11, followup_end),
      diabetes_survival_time = years_between(baseline_date, time_end),
      sex_numeric = case_when(sex == "Male" ~ 1, sex == "Female" ~ 0, TRUE ~ NA_real_),
      hba1c_ifcc_mmol_mol = as.numeric(glycated_haemoglobin),
      # UKB HbA1c 为 IFCC mmol/mol，模型统一使用 NGSP %
      glycated_haemoglobin = 0.09148 * hba1c_ifcc_mmol_mol + 2.152
    )

  audit0 <- data.frame(
    raw_n = nrow(joined),
    baseline_flag_positive = sum(joined$baseline_diabetes_flag == 1, na.rm = TRUE),
    baseline_flag_missing = sum(is.na(joined$baseline_diabetes_flag)),
    dm_icd_date_on_or_before_baseline = sum(joined$any_dm_date_on_or_before_baseline),
    baseline_negative = sum(joined$baseline_negative),
    study_end = as.character(study_end),
    outcome = "UKB first occurrence E11 after baseline (exact date)",
    hba1c_conversion = "NGSP% = 0.09148 * IFCC mmol/mol + 2.152",
    glucose_note = "UKB random (mostly non-fasting) glucose",
    subsample_n = subsample_n
  )

  out <- joined %>%
    filter(baseline_negative) %>%
    transmute(
      id = as.character(f.eid), baseline_date, age, sex_numeric,
      glycated_haemoglobin, glucose, hdl_cholesterol, triglycerides, wbc, BMI, waist,
      fasting_time = as.numeric(fasting_time),
      diabetes_survival_time, diabetes_event,
      onset_date_type = if_else(diabetes_event == 1L, "exact", "censored"),
      event_L_date = as.Date(NA), event_R_date = as.Date(NA)
    )
  ans <- finalize_analysis_cohort(out, "UKB")
  if (is.finite(subsample_n) && subsample_n > 0 && subsample_n < nrow(ans$data)) {
    set.seed(seed)
    ans$data <- ans$data[sort(sample.int(nrow(ans$data), subsample_n)), , drop = FALSE]
    ans$audit$analysis_n <- nrow(ans$data)
    ans$audit$events <- sum(ans$data$diabetes_event)
  }
  ans$data <- make_interval_columns(ans$data)
  ans$audit <- bind_cols(audit0, ans$audit)
  ans
}

# ------------------------- DFTJ 2013（体检区间） ----------------------------

clean_dftj_id <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- sub("^0+", "", sub("\\.0+$", "", x))
  x[x == ""] <- NA_character_
  x
}

clean_charls_id <- function(x) {
  x <- sub("^0+", "", sub("\\.0+$", "", trimws(as.character(x))))
  x[x == ""] <- NA_character_
  x
}

collapse_min_date <- function(df, date_col, out_name) {
  df %>%
    transmute(id, value = parse_date_flexible(.data[[date_col]])) %>%
    filter(!is.na(id)) %>%
    group_by(id) %>%
    summarise(!!out_name := min_date_or_na(value), .groups = "drop")
}

# 原管线中“左删失、以首次检出日期代替”的病例（区间左端缺失），在这里把左端
# 设为基线日期：这些人基线时已确认无糖尿病，发病必在基线与首次检出之间。
load_dftj2013_cohort <- function(dir = PATHS$dftj2013_dir, study_end = DFTJ_STUDY_END,
                                 fpg_cutoff = 7, hba1c_cutoff = 6.5) {
  rd <- function(x) read_csv(file.path(dir, x), show_col_types = FALSE, guess_max = 100000)
  baseline <- rd("baseline.csv")
  bdate <- rd("baseline_dates.csv")
  death <- rd("deaths.csv")
  dropout <- rd("dropouts.csv")
  outcome <- rd("diabetes_midpoint.csv")
  if ("HbA1c" %in% names(baseline)) names(baseline)[names(baseline) == "HbA1c"] <- "HBA1C"
  assert_columns(baseline, c("A_GRYBH", "AGE", "GENDER", "HBA1C", "GLU", "HDL", "TG", "WBC", "BMI", "WAIST"), "DFTJ 2013 baseline")
  assert_columns(outcome, c("A_GRYBH", "has_diabetes", "E11", "age_onset_date", "date_2013",
                            "status_2013", "onset_L", "onset_R"), "DFTJ outcome")

  for (nm in c("baseline", "bdate", "death", "dropout", "outcome")) {
    z <- get(nm); z$id <- clean_dftj_id(z$A_GRYBH); assign(nm, z)
  }
  assert_unique_id(baseline, "id", "DFTJ 2013 baseline")
  assert_unique_id(outcome, "id", "DFTJ outcome")

  bd2 <- collapse_min_date(bdate, "baseline_date", "baseline_date_2013")
  death2 <- collapse_min_date(death, "death_date", "death_date")
  dropout2 <- dropout %>%
    transmute(id, value = if_else(flag_yes(has_dropout), parse_date_flexible(dropout_date), as.Date(NA))) %>%
    group_by(id) %>% summarise(dropout_date = min_date_or_na(value), .groups = "drop")
  outcome2 <- outcome %>% transmute(
    id, has_diabetes = as.integer(has_diabetes),
    E11_original = parse_date_flexible(E11),
    age_onset_date = parse_date_flexible(age_onset_date),
    date_2013_outcome = parse_date_flexible(date_2013),
    status_2013 = as.integer(status_2013),
    onset_L = parse_date_flexible(onset_L), onset_R = parse_date_flexible(onset_R)
  )

  joined <- baseline %>%
    transmute(id, AGE, GENDER, HBA1C, GLU, HDL, TG, WBC, BMI, WAIST) %>%
    left_join(bd2, by = "id") %>% left_join(outcome2, by = "id") %>%
    left_join(dropout2, by = "id") %>% left_join(death2, by = "id") %>%
    mutate(
      baseline_date = coalesce(baseline_date_2013, date_2013_outcome),
      has_diabetes = coalesce(has_diabetes, 0L),
      prevalent_by_age = has_diabetes == 1L & coalesce(age_onset_date <= baseline_date, FALSE),
      prevalent_by_date = has_diabetes == 1L & coalesce(E11_original <= baseline_date, FALSE),
      prevalent_by_screen = coalesce(as.numeric(GLU) >= fpg_cutoff, FALSE) |
        coalesce(as.numeric(HBA1C) >= hba1c_cutoff, FALSE),
      eligible = coalesce(status_2013 == 0L, FALSE) & !prevalent_by_age & !prevalent_by_date & !prevalent_by_screen,
      death_after = if_else(coalesce(death_date > baseline_date, FALSE), death_date, as.Date(NA)),
      dropout_after = if_else(coalesce(dropout_date > baseline_date, FALSE), dropout_date, as.Date(NA)),
      followup_end = pmin(death_after, dropout_after, study_end, na.rm = TRUE),
      event_R_date = onset_R,
      event_L_date = pmax(coalesce(onset_L, baseline_date), baseline_date),
      event_mid = midpoint_date(event_L_date, event_R_date),
      detected_after_baseline = has_diabetes == 1L & coalesce(event_R_date > baseline_date, FALSE),
      diabetes_event = as.integer(eligible & detected_after_baseline & event_mid <= followup_end),
      time_end = if_else(diabetes_event == 1L, event_mid, followup_end),
      diabetes_survival_time = years_between(baseline_date, time_end),
      sex_numeric = case_when(as.numeric(GENDER) == 1 ~ 1, as.numeric(GENDER) == 2 ~ 0, TRUE ~ NA_real_)
    )

  el <- joined %>% filter(eligible)
  audit0 <- data.frame(
    raw_baseline_n = nrow(baseline),
    status_2013_negative = sum(joined$status_2013 == 0L, na.rm = TRUE),
    excluded_prevalent_by_age = sum(joined$prevalent_by_age, na.rm = TRUE),
    excluded_prevalent_by_date = sum(joined$prevalent_by_date, na.rm = TRUE),
    excluded_screen_FPG_or_HbA1c = sum(joined$prevalent_by_screen, na.rm = TRUE),
    eligible_baseline_negative = nrow(el),
    detected_after_baseline = sum(el$detected_after_baseline),
    detected_but_midpoint_after_followup_end = sum(el$detected_after_baseline & el$event_mid > el$followup_end),
    events_left_end_set_to_baseline = sum(el$detected_after_baseline & is.na(el$onset_L)),
    events_midpoint_differs_from_original_E11_gt1day = sum(
      el$diabetes_event == 1L & abs(as.numeric(el$event_mid - el$E11_original)) > 1, na.rm = TRUE),
    outcome = "Interval midpoint between last negative exam (or 2013 baseline) and first positive date"
  )

  out <- el %>% transmute(
    id, baseline_date, age = as.numeric(AGE), sex_numeric,
    glycated_haemoglobin = as.numeric(HBA1C), glucose = as.numeric(GLU),
    hdl_cholesterol = as.numeric(HDL), triglycerides = as.numeric(TG),
    wbc = as.numeric(WBC), BMI = as.numeric(BMI), waist = as.numeric(WAIST),
    diabetes_survival_time, diabetes_event,
    onset_date_type = if_else(diabetes_event == 1L, "midpoint", "censored"),
    event_L_date, event_R_date
  )
  ans <- finalize_analysis_cohort(out, "DFTJ_2013")
  ans$data <- make_interval_columns(ans$data)
  ans$audit <- bind_cols(audit0, ans$audit)
  ans
}

# ---------------------- CHARLS 2015（补充队列） ------------------------------

load_charls2015_cohort <- function(dir = PATHS$charls2015_dir, study_end = CHARLS2015_STUDY_END) {
  rd <- function(x) read_csv(file.path(dir, x), show_col_types = FALSE, guess_max = 100000)
  baseline <- rd("baseline.csv")
  outcome <- rd("diabetes_midpoint.csv")
  surv <- rd("survival.csv")
  assert_columns(baseline, c("ID", "baseline_date", "age", "sex", MARKERS), "CHARLS 2015 baseline")
  assert_columns(outcome, c("ID", "has_diabetes", "baseline_dm_status", "E15", "onset_L", "onset_R"), "CHARLS 2015 outcome")
  baseline$id <- clean_charls_id(baseline$ID)
  outcome$id <- clean_charls_id(outcome$ID)
  surv$id <- clean_charls_id(surv$ID)
  assert_unique_id(baseline, "id", "CHARLS 2015 baseline")
  assert_unique_id(outcome, "id", "CHARLS 2015 outcome")
  assert_unique_id(surv, "id", "CHARLS 2015 survival")

  joined <- baseline %>%
    transmute(id, baseline_date = parse_date_flexible(baseline_date), age = as.numeric(age), sex,
              across(all_of(MARKERS), as.numeric)) %>%
    left_join(outcome %>% transmute(
      id, outcome_record = TRUE, has_diabetes = as.integer(has_diabetes),
      baseline_dm_status = as.integer(baseline_dm_status),
      E15_original = parse_date_flexible(E15),
      onset_L = parse_date_flexible(onset_L), onset_R = parse_date_flexible(onset_R)
    ), by = "id") %>%
    left_join(surv %>% transmute(id, death_date = parse_date_flexible(death_date),
                                 dropout_date = parse_date_flexible(dropout_date)), by = "id") %>%
    mutate(
      has_diabetes = coalesce(has_diabetes, 0L),
      prevalent_by_date = has_diabetes == 1L & coalesce(onset_R <= baseline_date, FALSE),
      eligible = coalesce(outcome_record, FALSE) & coalesce(baseline_dm_status == 0L, FALSE) & !prevalent_by_date,
      followup_end = pmin(death_date, dropout_date, study_end, na.rm = TRUE),
      event_R_date = onset_R,
      event_L_date = pmax(coalesce(onset_L, baseline_date), baseline_date),
      event_mid = midpoint_date(event_L_date, event_R_date),
      detected_after_baseline = has_diabetes == 1L & coalesce(event_R_date > baseline_date, FALSE),
      diabetes_event = as.integer(eligible & detected_after_baseline & event_mid <= followup_end),
      time_end = if_else(diabetes_event == 1L, event_mid, followup_end),
      diabetes_survival_time = years_between(baseline_date, time_end),
      sex_numeric = case_when(as.numeric(sex) == 1 ~ 1, as.numeric(sex) == 2 ~ 0, TRUE ~ NA_real_)
    )
  el <- joined %>% filter(eligible)
  audit0 <- data.frame(
    raw_baseline_n = nrow(baseline),
    baseline_without_outcome_record = sum(!coalesce(joined$outcome_record, FALSE)),
    eligible_baseline_negative = nrow(el),
    detected_after_baseline = sum(el$detected_after_baseline),
    detected_but_midpoint_after_followup_end = sum(el$detected_after_baseline & el$event_mid > el$followup_end),
    events_left_end_set_to_baseline = sum(el$detected_after_baseline & is.na(el$onset_L)),
    outcome = "Interval midpoint (multisource fixed v3 onset interval); left end >= 2015 baseline"
  )
  out <- el %>% transmute(
    id, baseline_date, age, sex_numeric,
    glycated_haemoglobin,
    glucose = glucose / 18.018, hdl_cholesterol = hdl_cholesterol / 38.67,
    triglycerides = triglycerides / 88.57, wbc, BMI, waist,
    diabetes_survival_time, diabetes_event,
    onset_date_type = if_else(diabetes_event == 1L, "midpoint", "censored"),
    event_L_date, event_R_date
  )
  ans <- finalize_analysis_cohort(out, "CHARLS_2015")
  ans$data <- make_interval_columns(ans$data)
  ans$audit <- bind_cols(audit0, ans$audit)
  ans
}

# -------------------- 四队列分析包（CHNS/CHARLS/HRS/ELSA） -------------------

PACKAGE_COHORT_NAMES <- c(CHNS = "CHNS_2009", CHARLS = "CHARLS_2011", HRS = "HRS_2016", ELSA = "ELSA_2008")

# 每人每波的访谈日期；缺失时用该波调查年份区间的中点
package_wave_dates <- function(pkg, ef) {
  d <- switch(
    pkg,
    CHNS = parse_date_flexible(ef$chns_household_interview_date_yyyymmdd),
    CHARLS = {
      ok <- ef$charls_interview_month %in% 1:12 & is.finite(ef$charls_interview_year)
      out <- as.Date(rep(NA_character_, nrow(ef)))
      out[ok] <- as.Date(sprintf("%d-%02d-15", as.integer(ef$charls_interview_year[ok]), as.integer(ef$charls_interview_month[ok])))
      out
    },
    HRS = parse_date_flexible(ef$interview_midpoint_date),
    ELSA = {
      ok <- ef$interview_month %in% 1:12 & is.finite(ef$interview_year)
      out <- as.Date(rep(NA_character_, nrow(ef)))
      out[ok] <- as.Date(sprintf("%d-%02d-15", as.integer(ef$interview_year[ok]), as.integer(ef$interview_month[ok])))
      out
    }
  )
  # 日期必须落在该波调查年份区间内（容许前后各1年），否则视为无效
  lo <- as.Date(sprintf("%d-01-01", as.integer(ef$year_start) - 1L))
  hi <- as.Date(sprintf("%d-12-31", as.integer(ef$year_end) + 1L))
  d[!is.na(d) & (d < lo | d > hi)] <- NA
  d
}

load_package_cohort <- function(pkg, dir = PATHS$package_dir,
                                exclude_hba1c_ge_6_5 = EXCLUDE_BASELINE_HBA1C_GE_6_5) {
  cdir <- file.path(dir, pkg)
  a <- readRDS(file.path(cdir, "analysis.rds"))
  fl <- readRDS(file.path(cdir, "followup_long.rds"))
  ef <- readRDS(file.path(cdir, "extended_followup_long.rds"))
  cohort_name <- PACKAGE_COHORT_NAMES[[pkg]]

  ef$wave_date_observed <- package_wave_dates(pkg, ef)
  fl <- fl %>%
    mutate(wave_key = as.character(wave)) %>%
    left_join(ef %>% transmute(participant_id, wave_key = as.character(wave), wave_date_observed),
              by = c("participant_id", "wave_key")) %>%
    mutate(
      wave_num = suppressWarnings(as.numeric(wave_key)),
      wave_date_fallback = as.Date(sprintf("%d-01-01", as.integer(year_start))) +
        as.numeric(as.Date(sprintf("%d-12-31", as.integer(year_end))) -
                     as.Date(sprintf("%d-01-01", as.integer(year_start)))) / 2,
      wave_date = coalesce(wave_date_observed, wave_date_fallback),
      date_is_fallback = is.na(wave_date_observed)
    ) %>%
    arrange(participant_id, wave_num)

  base <- fl %>% filter(is_baseline) %>%
    transmute(participant_id, baseline_date = wave_date, baseline_date_fallback = date_is_fallback)
  fu <- fl %>% filter(!is_baseline, !is.na(diabetes_status)) %>%
    left_join(base, by = "participant_id") %>%
    filter(wave_date > baseline_date)

  first_pos <- fu %>% filter(diabetes_status == 1L) %>%
    group_by(participant_id) %>%
    summarise(R_date = min(wave_date), R_wave = wave_key[which.min(wave_date)],
              R_fallback = date_is_fallback[which.min(wave_date)], .groups = "drop")
  per_person <- base %>%
    left_join(first_pos, by = "participant_id") %>%
    left_join(
      fu %>% filter(diabetes_status == 0L) %>% dplyr::select(participant_id, neg_date = wave_date),
      by = "participant_id", relationship = "one-to-many"
    ) %>%
    group_by(participant_id, baseline_date, baseline_date_fallback, R_date, R_wave, R_fallback) %>%
    summarise(
      # 首次阳性前最后一次阴性（含基线）；无事件者为最后一次阴性
      L_date = max(c(baseline_date[1], neg_date[!is.na(neg_date) & (is.na(R_date[1]) | neg_date < R_date[1])])),
      .groups = "drop"
    )

  df <- a %>%
    left_join(per_person, by = "participant_id") %>%
    mutate(
      event_from_dates = as.integer(!is.na(R_date)),
      diabetes_event = event_from_dates,
      event_L_date = if_else(diabetes_event == 1L, L_date, as.Date(NA)),
      event_R_date = if_else(diabetes_event == 1L, R_date, as.Date(NA)),
      time_end = if_else(diabetes_event == 1L, midpoint_date(L_date, R_date), L_date),
      diabetes_survival_time = years_between(baseline_date, time_end),
      sex_numeric = case_when(sex == "male" ~ 1, sex == "female" ~ 0, TRUE ~ NA_real_)
    )

  audit0 <- data.frame(
    package_primary_n = nrow(a),
    package_incident = sum(a$incident_diabetes == 1L, na.rm = TRUE),
    event_status_mismatch_vs_package = sum(df$event_from_dates != df$incident_diabetes, na.rm = TRUE),
    first_positive_wave_mismatch = sum(df$diabetes_event == 1L &
                                         as.character(df$R_wave) != as.character(df$first_positive_wave), na.rm = TRUE),
    baseline_date_fallback = sum(df$baseline_date_fallback, na.rm = TRUE),
    event_R_date_fallback = sum(df$R_fallback %in% TRUE),
    baseline_hba1c_ge_6_5 = sum(df$baseline_hba1c_ge_6_5 %in% TRUE),
    hba1c_ge_6_5_excluded = isTRUE(exclude_hba1c_ge_6_5),
    outcome = "First later self-reported diabetes; midpoint between last negative and first positive interview"
  )
  if (audit0$event_status_mismatch_vs_package > 0) {
    warning(sprintf("%s: %d 人的事件状态与分析包不一致，请核查", cohort_name, audit0$event_status_mismatch_vs_package))
  }
  if (isTRUE(exclude_hba1c_ge_6_5)) df <- df %>% filter(!(baseline_hba1c_ge_6_5 %in% TRUE))

  out <- df %>% transmute(
    id = participant_id, baseline_date,
    age = age_years, sex_numeric,
    glycated_haemoglobin = hba1c_percent, glucose = glucose_mmol_l,
    hdl_cholesterol = hdl_mmol_l, triglycerides = triglycerides_mmol_l,
    wbc = wbc_10e9_l, BMI = bmi_kg_m2, waist = waist_cm,
    diabetes_survival_time, diabetes_event,
    onset_date_type = if_else(diabetes_event == 1L, "midpoint", "censored"),
    event_L_date, event_R_date
  )
  ans <- finalize_analysis_cohort(out, cohort_name)
  ans$data <- make_interval_columns(ans$data)
  ans$audit <- bind_cols(audit0, ans$audit)
  ans
}

load_external_cohort <- function(name) {
  switch(
    name,
    DFTJ_2013 = load_dftj2013_cohort(),
    CHARLS_2015 = load_charls2015_cohort(),
    CHNS_2009 = load_package_cohort("CHNS"),
    CHARLS_2011 = load_package_cohort("CHARLS"),
    HRS_2016 = load_package_cohort("HRS"),
    ELSA_2008 = load_package_cohort("ELSA"),
    stop_bad("未知外部队列 %s", name)
  )
}
