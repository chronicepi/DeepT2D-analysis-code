source(file.path(Sys.getenv("T2D9_CODE_ROOT"),"R/topics6_functions.R"),encoding="UTF-8")

COMP_DIR <- file.path(PROJECT_ROOT, "DFTJ_Derived", "Diabetes_Prediction_code_data", "Comparative_models_data")
COMPARATORS <- c("QDiabetes", "QDiabetesC", "TOPICS6", "ARIC", "FOS", "CDRS", "NCDRS")

COMP_ALL_VARS <- c("smoking", "smoking_current", "parent_binary", "family_cat3", "treated_hypertension", "steroids",
                   "baseline_cvd", "height", "SBP", "ethnic_group", "tdi", "statins", "atypical_antipsychotics",
                   "severe_mental_illness", "pcos")
# v3 改用 UKB 基线自报用药（字段 20003）重新构建全身糖皮质激素、他汀、第二代抗精神病药，
# 以及自报疾病（字段 20002）中的精神分裂症/双相障碍、多囊卵巢综合征（scripts/36），只用于 UKB 完整版本。
COHORT_AVAIL <- list(
  UKB = COMP_ALL_VARS,
  DFTJ_2013 = c("smoking", "parent_binary", "family_cat3", "treated_hypertension",
                "baseline_cvd", "height", "SBP", "ethnic_group"),
  CHARLS_2011 = c("smoking", "treated_hypertension", "baseline_cvd", "SBP", "ethnic_group"),
  CHNS_2009 = c("smoking", "SBP", "ethnic_group"),
  HRS_2016 = c("smoking", "SBP", "ethnic_group"),
  # ELSA W4 的“是否曾吸烟”对多数人不适用（-1），只能用“目前是否吸烟”
  ELSA_2008 = c("smoking_current", "SBP", "ethnic_group")
)
ETHNIC_LEVELS <- c("White", "South_Asian", "Black", "Chinese", "Other")

smoking3 <- function(ever, current) {
  # 0 从不；1 既往；2 当前。从不吸烟者常跳过“目前是否吸烟”
  out <- rep(NA_real_, length(ever))
  out[ever %in% 0] <- 0
  out[ever %in% 1 & current %in% 0] <- 1
  out[current %in% 1] <- 2
  out
}

# 返回 id + 统一编码的对比变量；缺失者保留 NA
load_comparator_covariates <- function(cohort_name) {
  pkg <- PATHS$package_dir
  switch(
    cohort_name,
    UKB = {
      u <- file.path(COMP_DIR, "CDRS", "UKB", "data"); q <- file.path(COMP_DIR, "QDScore", "UKB", "data")
      rr <- function(f, ...) readRDS(f) %>% transmute(id = as.character(f.eid), ...) %>% distinct(id, .keep_all = TRUE)
      rc <- function(f, v, nm) read_csv(f, show_col_types = FALSE) %>%
        transmute(id = as.character(f.eid), !!nm := as.numeric(.data[[v]])) %>% distinct(id, .keep_all = TRUE)
      socdem <- rr(file.path(u, "ukb_socdem.rds"), ethnic_raw = ethnic_raw, tdi = tdi)
      socdem %>%
        left_join(rc(file.path(u, "UKB_family_diabetes_scored.csv"), "diabetes_family", "family_cat3"), by = "id") %>%
        left_join(rc(file.path(q, "UKB_family_diabetes_scored_parents_only.csv"), "diabetes_family", "family_parent"), by = "id") %>%
        left_join(rr(file.path(u, "UKB_smoking.rds"), smoking = as.numeric(smoking)), by = "id") %>%
        left_join(rr(file.path(u, "UKB_treated_hypertension.rds"), treated_hypertension = as.numeric(treated_hypertension)), by = "id") %>%
        left_join(readRDS(file.path(OUTPUT_ROOT, "32_DeepT2D", "ukb_qdiabetes_extra_vars.rds")) %>%
                    transmute(id, steroids = steroids_valid, statins, atypical_antipsychotics, severe_mental_illness, pcos), by = "id") %>%
        left_join(rr(file.path(q, "ukb_baseline_cvd_status.rds"), baseline_cvd = as.numeric(baseline_cvd)), by = "id") %>%
        left_join(rr(file.path(u, "ukb_weight.rds"), height = as.numeric(height)), by = "id") %>%
        left_join(rr(file.path(COMP_DIR, "ukb_baseline_measurement.rds"), SBP = as.numeric(systolic)), by = "id") %>%
        transmute(
          id, tdi = as.numeric(tdi),
          smoking = ifelse(smoking %in% 0:2, smoking, NA_real_),
          family_cat3 = ifelse(family_cat3 %in% 0:2, family_cat3, NA_real_),
          parent_binary = ifelse(is.finite(family_parent), as.numeric(family_parent > 0), NA_real_),
          treated_hypertension, steroids, baseline_cvd, height, SBP, statins, atypical_antipsychotics,
          severe_mental_illness, pcos,
          ethnic_group = case_when(
            ethnic_raw %in% c(1, 1001, 1002, 1003) ~ "White",
            ethnic_raw %in% c(3001, 3002, 3003) ~ "South_Asian",
            ethnic_raw %in% c(4, 4001, 4002, 4003) ~ "Black",
            ethnic_raw == 5 ~ "Chinese",
            ethnic_raw %in% c(2, 2001, 2002, 2003, 2004, 3, 3004, 6) ~ "Other",
            TRUE ~ NA_character_
          )
        )
    },
    DFTJ_2013 = read_csv(file.path(PATHS$dftj2013_dir, "DFTJ2013_comparator_covariates.csv"), show_col_types = FALSE) %>%
      transmute(id = clean_dftj_id(id), smoking = ifelse(smoking %in% 0:2, smoking, NA_real_),
                parent_binary = diabetes_parent_binary, family_cat3 = diabetes_family_parent_sibling_category,
                treated_hypertension = drug_hypertension, steroids = hormone_use, baseline_cvd,
                height = as.numeric(height), SBP = as.numeric(SBP), ethnic_group = "Chinese") %>%
      distinct(id, .keep_all = TRUE),
    CHARLS_2011 = {
      rd <- function(f) read_csv(f, show_col_types = FALSE, col_types = cols(ID = col_character(), .default = col_double())) %>%
        mutate(key = clean_charls_id(ID)) %>% select(-ID) %>% distinct(key, .keep_all = TRUE)
      ids <- readRDS(file.path(pkg, "CHARLS", "analysis.rds"))$participant_id
      data.frame(id = ids, key = clean_charls_id(ids)) %>%
        left_join(rd(file.path(COMP_DIR, "CDRS", "charls", "data", "charls2011_smoking.csv")), by = "key") %>%
        left_join(rd(file.path(COMP_DIR, "CDRS", "charls", "data", "charls2011_drug_hypertension.csv")), by = "key") %>%
        left_join(rd(file.path(COMP_DIR, "QDScore", "charls", "data", "baseline_cvd_status.csv")), by = "key") %>%
        left_join(rd(file.path(COMP_DIR, "ARIC", "charls", "data", "charls2011_blood_pressure.csv")), by = "key") %>%
        transmute(id, smoking = ifelse(smoking %in% 0:2, smoking, NA_real_),
                  treated_hypertension = drug_hypertension, baseline_cvd, SBP = sbp, ethnic_group = "Chinese")
    },
    CHNS_2009 = readRDS(file.path(pkg, "CHNS", "extended_baseline.rds")) %>%
      transmute(id = participant_id,
                smoking = smoking3(ifelse(chns_ever_smoked_source_code %in% 0:1, chns_ever_smoked_source_code, NA),
                                   ifelse(chns_current_smoker_source_code %in% 0:1, chns_current_smoker_source_code, NA)),
                SBP = rowMeans(cbind(chns_sbp1_mmhg, chns_sbp2_mmhg, chns_sbp3_mmhg), na.rm = TRUE),
                ethnic_group = "Chinese") %>%
      mutate(SBP = ifelse(is.finite(SBP), SBP, NA_real_)),
    HRS_2016 = readRDS(file.path(pkg, "HRS", "extended_baseline.rds")) %>%
      transmute(id = participant_id, smoking = smoking3(ever_smoked, current_smoker),
                SBP = as.numeric(systolic_bp_mm_hg),
                ethnic_group = case_when(race_masked_source_code == 1 ~ "White", race_masked_source_code == 2 ~ "Black",
                                         race_masked_source_code == 3 ~ "Other", TRUE ~ NA_character_)),
    ELSA_2008 = readRDS(file.path(pkg, "ELSA", "extended_baseline.rds")) %>%
      transmute(id = participant_id,
                smoking_current = ifelse(elsa_w4_current_smoker_source_code %in% 0:1, elsa_w4_current_smoker_source_code, NA_real_),
                SBP = as.numeric(elsa_w4_systolic_bp_mmhg),
                ethnic_group = case_when(elsa_w4_ethnicity_white_nonwhite_code == 1 ~ "White",
                                         elsa_w4_ethnicity_white_nonwhite_code == 2 ~ "Other", TRUE ~ NA_character_)),
    stop_bad("未知队列 %s", cohort_name)
  )
}

# 加入派生变量；只保留该队列可得的变量
prepare_comparator_data <- function(df, cov, avail) {
  cov <- cov[, intersect(c("id", avail), names(cov)), drop = FALSE]
  d <- df %>% left_join(cov, by = "id")
  d %>% bind_cols(topics6_features(d)) %>% mutate(
    SBP = if ("SBP" %in% avail) ifelse(SBP >= 60 & SBP <= 300, SBP, NA_real_) else NULL,
    height = if ("height" %in% avail) ifelse(height >= 100 & height <= 220, height, NA_real_) else NULL,
    sex_factor = factor(sex_numeric, levels = c(0, 1), labels = c("Female", "Male")),
    bmi_cat = factor(case_when(BMI < 25 ~ "<25", BMI < 27.5 ~ "25-27.49", BMI < 30 ~ "27.5-29.99", TRUE ~ ">=30"),
                     levels = c("<25", "25-27.49", "27.5-29.99", ">=30")),
    smoking_current = if ("smoking" %in% avail) as.numeric(smoking == 2) else if ("smoking_current" %in% avail) as.numeric(smoking_current) else NULL,
    smoking_cat = if ("smoking" %in% avail) factor(smoking, levels = 0:2, labels = c("Never", "Previous", "Current")) else NULL,
    family_cat = if ("family_cat3" %in% avail) factor(family_cat3, levels = 0:2, labels = c("None", "One", "Both")) else NULL,
    htn_meds = if ("treated_hypertension" %in% avail) factor(treated_hypertension, levels = 0:1, labels = c("No", "Yes")) else NULL,
    steroid_cat = if ("steroids" %in% avail) factor(steroids, levels = 0:1, labels = c("No", "Yes")) else NULL,
    ethnic_group = if ("ethnic_group" %in% avail) factor(ethnic_group, levels = ETHNIC_LEVELS) else NULL,
    race_binary = if ("ethnic_group" %in% avail) as.numeric(ethnic_group != "White") else NULL,
    family_any = if (any(c("parent_binary", "family_cat3") %in% avail))
      pmax(if ("parent_binary" %in% avail) as.numeric(parent_binary) else NA_real_,
           if ("family_cat3" %in% avail) as.numeric(family_cat3 > 0) else NA_real_, na.rm = TRUE) else NULL,
    # QDiabetes-2018 C 的 HbA1c 项（IFCC mmol/mol）：hb1 = (HbA1c/10)^0.5，hb2 = HbA1c/10
    hba1c_ifcc = (glycated_haemoglobin - 2.152) / 0.09148, hb1 = sqrt(pmax(hba1c_ifcc, 1) / 10), hb2 = hba1c_ifcc / 10,
    # NCDRS（Zhou 2013）分类；UKB 几乎无 <40 岁者，重拟合时把 <45 岁合并为参照类（原文 20–44 岁分 4 类）
    ncdrs_age = factor(case_when(age < 45 ~ "<45", age < 50 ~ "45-49", age < 55 ~ "50-54", age < 60 ~ "55-59",
                                 age < 65 ~ "60-64", TRUE ~ ">=65"), levels = c("<45", "45-49", "50-54", "55-59", "60-64", ">=65")),
    ncdrs_bmi = factor(case_when(BMI < 22 ~ "<22", BMI < 24 ~ "22-23.9", BMI < 30 ~ "24-29.9", TRUE ~ ">=30"), levels = c("<22", "22-23.9", "24-29.9", ">=30")),
    ncdrs_waist = factor(pmin(pmax(floor((waist - ifelse(sex_numeric == 1, 75, 70)) / 5) + 1, 0), 5), levels = 0:5),
    ncdrs_sbp = if ("SBP" %in% avail) factor(pmin(pmax(floor((SBP - 110) / 10) + 1, 0), 6), levels = 0:6) else NULL,
    age10 = age / 10, bmi10 = BMI / 10,
    age1_w = sqrt(age10), age2_w = age10^3, bmi1_w = bmi10, bmi2_w = bmi10^3,
    age1_m = log(age10), age2_m = age10^3, bmi1_m = bmi10^2, bmi2_m = bmi10^3
  )
}

comparator_terms <- function(score, avail, sex = NULL) {
  avail2 <- if ("smoking" %in% avail) c(avail, "smoking_current") else avail
  if (any(c("parent_binary", "family_cat3") %in% avail)) avail2 <- c(avail2, "family_any")
  has <- function(v) all(v %in% avail2)
  keep <- function(terms) unlist(lapply(terms, function(t) if (has(t[[2]])) t[[1]] else NULL))
  switch(
    score,
    QDiabetes = {
      s <- if (sex == "Female") "w" else "m"
      a <- paste0(c("age1_", "age2_"), s); b <- paste0(c("bmi1_", "bmi2_"), s)
      keep(list(
        list(c(a, b), character(0)),
        list("smoking_current", "smoking_current"), list("parent_binary", "parent_binary"),
        list("treated_hypertension", "treated_hypertension"), list("baseline_cvd", "baseline_cvd"),
        list("statins", "statins"), list("atypical_antipsychotics", "atypical_antipsychotics"),
        list("severe_mental_illness", "severe_mental_illness"),
        list(if (sex == "Female") "pcos" else NULL, "pcos"),
        list(sprintf("(%s + %s):statins", a[1], a[2]), "statins"),
        list(sprintf("(%s + %s):atypical_antipsychotics", a[1], a[2]), "atypical_antipsychotics"),
        list("steroids", "steroids"), list("tdi", "tdi"), list("ethnic_group", "ethnic_group"),
        list(sprintf("(%s + %s):(%s + %s)", a[1], a[2], b[1], b[2]), character(0)),
        list(sprintf("(%s + %s):smoking_current", a[1], a[2]), "smoking_current"),
        list(sprintf("(%s + %s):parent_binary", a[1], a[2]), "parent_binary")
      ))
    },
    QDiabetesC = {
      s <- if (sex == "Female") "w" else "m"
      a <- paste0(c("age1_", "age2_"), s); b <- paste0(c("bmi1_", "bmi2_"), s)
      keep(list(
        list(c(a, b, "hb1", "hb2"), character(0)),
        list("smoking_current", "smoking_current"), list("parent_binary", "parent_binary"),
        list("treated_hypertension", "treated_hypertension"), list("baseline_cvd", "baseline_cvd"),
        list("statins", "statins"), list("atypical_antipsychotics", "atypical_antipsychotics"),
        list("severe_mental_illness", "severe_mental_illness"),
        list(if (sex == "Female") "pcos" else NULL, "pcos"),
        list(sprintf("(%s + %s):statins", a[1], a[2]), "statins"),
        list(sprintf("(%s + %s):atypical_antipsychotics", a[1], a[2]), "atypical_antipsychotics"),
        list("steroids", "steroids"), list("tdi", "tdi"), list("ethnic_group", "ethnic_group"),
        list(sprintf("(%s + %s):(%s + %s)", a[1], a[2], b[1], b[2]), character(0)),
        list(sprintf("(%s + %s):(hb1 + hb2)", a[1], a[2]), character(0)),
        list(sprintf("(%s + %s):parent_binary", a[1], a[2]), "parent_binary")
      ))
    },
    SAHS = keep(list(list(c("age", "sex_factor", "glucose", "hdl_cholesterol", "BMI"), character(0)),
                     list("race_binary", "ethnic_group"), list("SBP", "SBP"), list("family_any", "family_any"))),
    NCDRS = keep(list(list(c("ncdrs_age", "sex_factor", "ncdrs_bmi", "ncdrs_waist"), character(0)),
                      list("ncdrs_sbp", "SBP"), list("family_any", "family_any"))),
    TOPICS6 = keep(list(list(c("t6_bmi_mid","t6_bmi_high","t6_fpg_mid","t6_fpg_high","t6_hb_mid","t6_hb_high"),character(0)),list("t6_family","family_any"),list("t6_smoking","smoking_current"))),
    Kawasoe = c("age", "sex_factor", "BMI", "glucose", "glycated_haemoglobin"),
    ARIC = keep(list(list(c("age", "waist", "triglycerides", "glucose", "hdl_cholesterol"), character(0)),
                     list("race_binary", "ethnic_group"), list("SBP", "SBP"), list("height", "height"),
                     list("parent_binary", "parent_binary"))),
    CDRS = keep(list(list(c("age", "sex_factor", "bmi_cat"), character(0)), list("family_cat", "family_cat3"),
                     list(if ("smoking" %in% avail) "smoking_cat" else "smoking_current", "smoking_current"),
                     list("htn_meds", "treated_hypertension"),
                     list("steroid_cat", "steroids"))),
    FOS = keep(list(list(c("age", "sex_factor", "BMI", "hdl_cholesterol", "triglycerides", "glucose"), character(0)),
                    list("parent_binary", "parent_binary"), list("SBP", "SBP")))
  )
}

comparator_continuous <- function(score, terms) {
  cand <- switch(score,
    QDiabetes = c("tdi", "age1_w", "age2_w", "bmi1_w", "bmi2_w", "age1_m", "age2_m", "bmi1_m", "bmi2_m"),
    ARIC = c("age", "waist", "SBP", "height", "triglycerides", "glucose", "hdl_cholesterol"),
    CDRS = "age",
    FOS = c("age", "SBP", "BMI", "hdl_cholesterol", "triglycerides", "glucose"),
    QDiabetesC = c("tdi", "age1_w", "age2_w", "bmi1_w", "bmi2_w", "age1_m", "age2_m", "bmi1_m", "bmi2_m", "hb1", "hb2"),
    SAHS = c("age", "glucose", "hdl_cholesterol", "BMI", "SBP"),
    NCDRS = character(0),
    Kawasoe = c("age", "BMI", "glucose", "glycated_haemoglobin"))
  intersect(cand, unique(unlist(strsplit(gsub("[():+ ]", " ", paste(terms, collapse = " ")), " +"))))
}

comparator_required_vars <- function(avail) {
  base <- c(PREDICTORS)
  c(base, intersect(avail, COMP_ALL_VARS))
}

# 在 UKB 数据上拟合一个评分的某个变量版本；返回可对任意队列打分的对象
fit_comparator <- function(score, ukb_d, avail) {
  strata <- if (score %in% c("QDiabetes", "QDiabetesC")) c("Female", "Male") else "All"
  parts <- lapply(strata, function(sx) {
    d <- if (sx == "All") ukb_d else ukb_d[ukb_d$sex_factor == sx, , drop = FALSE]
    terms <- comparator_terms(score, avail, if (sx == "All") NULL else sx)
    cont <- comparator_continuous(score, terms)
    pp <- fit_robust_preprocess(d, cont, 0.01)
    f <- as.formula(paste("Surv(diabetes_survival_time, diabetes_event) ~", paste(terms, collapse = " + ")))
    fit <- coxph(f, data = pp$data, ties = "efron", x = FALSE, y = FALSE, model = FALSE)
    list(sex = sx, terms = terms, params = pp$params, fit = slim_coxph(fit))
  })
  structure(list(score = score, avail = avail, parts = parts), class = "t2d9_comparator")
}

predict_comparator <- function(obj, d) {
  s <- rep(NA_real_, nrow(d))
  for (p in obj$parts) {
    idx <- if (p$sex == "All") seq_len(nrow(d)) else which(d$sex_factor == p$sex)
    if (!length(idx)) next
    dd <- apply_robust_preprocess(d[idx, , drop = FALSE], p$params)
    if ("ethnic_group" %in% names(dd)) dd$ethnic_group <- factor(dd$ethnic_group, levels = ETHNIC_LEVELS)
    s[idx] <- as.numeric(predict(p$fit, newdata = dd, type = "lp"))
  }
  s
}

# Model-origin safeguards for the corrected analysis.
assert_published_comparators <- function(comparators) {
  selected <- intersect(names(comparators), COMPARATORS)
  bad <- selected[!vapply(comparators[selected], function(b) identical(b$coefficients,"published"), logical(1))]
  if (length(bad)) stop("Non-published or unlabelled comparator bundle: ",paste(bad,collapse=", "),
    ". Rebuild with 35_build_deept2d_bundle.R before updating.",call.=FALSE)
  invisible(TRUE)
}

write_published_policy <- function(directory) {
  dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  write.csv(data.frame(Model=COMPARATORS,Coefficient_source="published"),
    file.path(directory,"comparator_policy.csv"),row.names=FALSE)
}

assert_published_prediction_policy <- function(directory) {
  file <- file.path(directory,"comparator_policy.csv")
  if (!file.exists(file)) stop("Missing corrected comparator provenance in ",directory,
    "; regenerate predictions before using these results.",call.=FALSE)
  p <- read.csv(file,stringsAsFactors=FALSE)
  if (!all(c("Model","Coefficient_source") %in% names(p)) ||
      !setequal(p$Model,COMPARATORS) || any(p$Coefficient_source != "published"))
    stop("Prediction inputs do not document seven published-coefficient comparators",call.=FALSE)
  invisible(TRUE)
}
