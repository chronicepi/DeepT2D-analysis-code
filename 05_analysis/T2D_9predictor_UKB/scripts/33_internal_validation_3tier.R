# 第33步：UKB 三层内部验证（地理 / 10 次随机 / 5 组中心）
#   每个划分：DeepT2D 在训练集训练（Python，deept2d.py splits）；各对比评分在同一训练集按原发表结构拟合；
#   分数→5 年风险映射均在训练集上以 Cox(score) 估计；在测试集评价。
#   层级1（英格兰 → 苏格兰+威尔士）另做 1000 次配对 bootstrap、按年份时依 AUC、十分位校准与亚组。
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "33_internal_validation"); dir.create(OUT, showWarnings = FALSE)
DT <- file.path(OUTPUT_ROOT, "32_DeepT2D")
N_BOOT <- env_int("T2D9_N_INTERNAL_BOOT", 1000L)
t0 <- 5

dev <- read_csv(file.path(DT, "ukb_dev_data.csv"), show_col_types = FALSE, col_types = cols(id = col_character(), .default = col_guess()))
ukb <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))$data
ud <- prepare_comparator_data(ukb, load_comparator_covariates("UKB"), COHORT_AVAIL$UKB)
need <- intersect(COHORT_AVAIL$UKB, names(ud))
ud <- ud %>% filter(if_all(all_of(need), ~ !is.na(.x)))          # UKB 共同完整病例样本
ud <- ud %>% inner_join(dev %>% select(-any_of(c(PREDICTORS, "time", "event"))), by = "id")
message(sprintf("UKB 共同样本 %d 人", nrow(ud)))

map_on <- function(s, dd) {
  cal <- coxph(Surv(dd$diabetes_survival_time, dd$diabetes_event) ~ s)
  list(beta = coef(cal)[1], basehaz = basehaz(cal, centered = FALSE)[, c("time", "hazard")])
}
risks_for_split <- function(sp) {
  tr <- ud[ud[[sp]] %in% "train", ]; te <- ud[ud[[sp]] %in% "test", ]
  sc <- read_csv(file.path(DT, "split_scores", paste0(sp, ".csv")), show_col_types = FALSE, col_types = cols(id = col_character(), part = col_character(), .default = col_double()))
  s_tr <- sc$score[sc$part == "train"][match(tr$id, sc$id[sc$part == "train"])]
  s_te <- sc$score[sc$part == "test"][match(te$id, sc$id[sc$part == "test"])]
  ok_tr <- is.finite(s_tr); tr <- tr[ok_tr, ]; s_tr <- s_tr[ok_tr]
  ok_te <- is.finite(s_te); te <- te[ok_te, ]; s_te <- s_te[ok_te]
  mp <- map_on(s_tr, tr)
  R <- list(DeepT2D = risk_from_mapping(s_te, mp$beta, mp$basehaz, t0))
  for (m in COMPARATORS) {
    obj <- fit_comparator(m, tr, COHORT_AVAIL$UKB)
    a <- predict_comparator(obj, tr); mp <- map_on(a, tr)
    R[[m]] <- risk_from_mapping(predict_comparator(obj, te), mp$beta, mp$basehaz, t0)
  }
  list(te = te, R = do.call(cbind, R))
}

splits <- c("tier1", sprintf("rand%02d", 1:10), sprintf("centre%d", 1:5))
tier_of <- function(sp) ifelse(sp == "tier1", "Geographic (England to Scotland and Wales)", ifelse(grepl("^rand", sp), "Random 70/30 splits of England", "Held-out centre groups"))
rows <- list(); keep <- NULL
for (sp in splits) {
  x <- risks_for_split(sp)
  time <- x$te$diabetes_survival_time; event <- x$te$diabetes_event
  km <- fit_censor_km(time, event)
  m <- t(sapply(colnames(x$R), function(k) comparison_metrics(time, event, x$R[, k], t0, km)))
  rows[[sp]] <- data.frame(Tier = tier_of(sp), Split = sp, Method = rownames(m), N = length(time),
                           Events_5y = sum(event == 1 & time <= t0), m, row.names = NULL)
  message(sprintf("[%s] n=%d  C: %s", sp, length(time), paste(sprintf("%s=%.3f", rownames(m), m[, "C_index"]), collapse = " ")))
  if (sp == "tier1") keep <- x
}
allm <- bind_rows(rows)
write_csv(allm, file.path(OUT, "internal_validation_all_splits.csv"))
write_csv(allm %>% group_by(Tier, Method) %>% summarise(across(c(C_index, AUC_t0, Calibration_slope, OE_ratio, Brier), list(mean = mean, min = min, max = max)), .groups = "drop"),
          file.path(OUT, "internal_validation_tier_summary.csv"))

# ---------------- 层级1：bootstrap、时依 AUC、十分位校准、亚组 ----------------
te <- keep$te; R <- keep$R; time <- te$diabetes_survival_time; event <- te$diabetes_event
write_csv(data.frame(id = te$id, time = time, event = event, sex = te$sex_numeric, age = te$age, BMI = te$BMI,
                     ethnic_group = as.character(te$ethnic_group), R), file.path(OUT, "tier1_test_predictions.csv"))
one <- function(idx) {
  km <- fit_censor_km(time[idx], event[idx])
  m <- t(sapply(colnames(R), function(k) comparison_metrics(time[idx], event[idx], R[idx, k], t0, km)))
  list(m = m, d = sweep(m, 2, m["DeepT2D", ], "-"))
}
pt <- one(seq_along(time))
bs <- par_lapply(seq_len(N_BOOT), function(b) { set.seed(SEED + b); one(sample.int(length(time), replace = TRUE)) })
bm <- simplify2array(lapply(bs, `[[`, "m")); bd <- simplify2array(lapply(bs, `[[`, "d"))
tab <- bind_rows(lapply(rownames(pt$m), function(k) bind_rows(lapply(colnames(pt$m), function(v) data.frame(
  Method = k, Metric = v, Estimate = pt$m[k, v], Lower_95 = quantile(bm[k, v, ], .025, na.rm = TRUE), Upper_95 = quantile(bm[k, v, ], .975, na.rm = TRUE),
  Diff_vs_DeepT2D = pt$d[k, v], Diff_L95 = quantile(bd[k, v, ], .025, na.rm = TRUE), Diff_U95 = quantile(bd[k, v, ], .975, na.rm = TRUE))))))
write_csv(tab, file.path(OUT, "tier1_geographic_metrics_95CI.csv"))

# 按年份时依 AUC（1–10 年；风险排序用 5 年风险）
auc_rows <- bind_rows(lapply(1:10, function(yr) bind_rows(lapply(colnames(R), function(k) data.frame(
  Year = yr, Method = k, AUC = auc_time_t0(time, event, qlogis(pmin(pmax(R[, k], 1e-8), 1 - 1e-8)), yr))))))
write_csv(auc_rows, file.path(OUT, "tier1_time_dependent_auc.csv"))

grp <- list(Sex = ifelse(te$sex_numeric == 1, "Men", "Women"),
            Age = as.character(cut(te$age, c(-Inf, 50, 60, Inf), right = FALSE, labels = c("<50", "50-59", ">=60"))),
            BMI = as.character(cut(te$BMI, c(-Inf, 25, 30, Inf), right = FALSE, labels = c("<25", "25-29.9", ">=30"))),
            Ethnicity = ifelse(te$ethnic_group == "White", "White", "Non-White"))
sub <- bind_rows(lapply(names(grp), function(g) bind_rows(lapply(sort(unique(grp[[g]])), function(l) {
  idx <- which(grp[[g]] == l)
  bind_rows(lapply(colnames(R), function(k) {
    v <- tryCatch(comparison_metrics(time[idx], event[idx], R[idx, k], t0), error = function(e) NULL)
    if (is.null(v)) return(NULL)
    data.frame(Subgroup = g, Level = l, N = length(idx), Events_5y = sum(event[idx] == 1 & time[idx] <= t0), Method = k, t(v))
  }))
}))))
write_csv(sub, file.path(OUT, "tier1_subgroups.csv"))
options(width = 200)
print(tab %>% filter(Metric %in% c("C_index", "Calibration_slope", "OE_ratio")) %>% mutate(v = sprintf("%.3f (%.3f-%.3f)", Estimate, Lower_95, Upper_95)) %>%
        select(Method, Metric, v) %>% tidyr::pivot_wider(names_from = Metric, values_from = v))
print(allm %>% group_by(Tier, Method) %>% summarise(C = sprintf("%.3f (%.3f-%.3f)", mean(C_index), min(C_index), max(C_index)), .groups = "drop") %>%
        tidyr::pivot_wider(names_from = Tier, values_from = C))
