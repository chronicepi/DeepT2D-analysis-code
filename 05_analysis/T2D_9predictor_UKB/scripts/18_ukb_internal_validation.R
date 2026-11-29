# 第18步：UKB 内部验证（留出测试集 T，从未用于拟合或调参）与公平性亚组分析
#   所有方法在 A 集拟合（DeepSurv 另用 B 集早停），在 T 集评估；1000 次配对 bootstrap
#   经典评分用 UKB 完整版变量结构
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
BENCH <- file.path(OUTPUT_ROOT, "model_benchmark")
OUT <- file.path(OUTPUT_ROOT, "17_ukb_internal_validation")
dir.create(OUT, showWarnings = FALSE)
N_BOOT <- env_int("T2D9_N_INTERNAL_BOOT", 1000L)
t0 <- HORIZON_YEARS

ukb <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))$data
split <- read_csv(file.path(BENCH, "ukb_benchmark_data.csv"), show_col_types = FALSE, col_types = cols(id = col_character(), split = col_character(), .default = col_double())) %>%
  select(id, split)
d <- prepare_comparator_data(ukb, load_comparator_covariates("UKB"), COHORT_AVAIL$UKB) %>% left_join(split, by = "id")
need <- intersect(COHORT_AVAIL$UKB, names(d))
d <- d %>% filter(if_all(all_of(need), ~ !is.na(.x)))   # 共同完整病例样本
A <- d[d$split == "A", ]; Tt <- d[d$split == "T", ]
message(sprintf("UKB 共同样本：A=%d（事件 %d），T=%d（事件 %d）", nrow(A), sum(A$diabetes_event), nrow(Tt), sum(Tt$diabetes_event)))

# 各方法在 T 上的分数与由 A 得到的风险映射
map_on <- function(s, dd) { cal <- coxph(Surv(dd$diabetes_survival_time, dd$diabetes_event) ~ s)
  list(beta = coef(cal)[1], basehaz = basehaz(cal, centered = FALSE)[, c("time", "hazard")]) }
risks <- list()
ds <- read_csv(file.path(BENCH, "scores", "deepsurv.csv"), show_col_types = FALSE, col_types = cols(id = col_character(), split = col_character()))
dsB <- ds %>% filter(split == "B"); dsT <- ds %>% filter(split == "T")
B <- split %>% filter(split == "B") %>% inner_join(ukb %>% select(id, diabetes_survival_time, diabetes_event), by = "id")
sB <- dsB$score[match(B$id, dsB$id)]
mp <- map_on(sB, B)   # DeepSurv 的分数→风险映射用 B 集（其训练集 A 只用于拟合网络）
risks$DeepSurv <- risk_from_mapping(dsT$score[match(Tt$id, dsT$id)], mp$beta, mp$basehaz, t0)
f_simple <- fit_simple_cox_bundle(A, "A")
sA <- model_score(f_simple, A); mp <- map_on(sA, A)
risks$SimpleCox <- risk_from_mapping(model_score(f_simple, Tt), mp$beta, mp$basehaz, t0)
for (sc in COMPARATORS) {
  obj <- fit_comparator(sc, A, COHORT_AVAIL$UKB)
  sA <- predict_comparator(obj, A); mp <- map_on(sA, A)
  risks[[sc]] <- risk_from_mapping(predict_comparator(obj, Tt), mp$beta, mp$basehaz, t0)
}
R <- do.call(cbind, risks)
time <- Tt$diabetes_survival_time; event <- Tt$diabetes_event
write_csv(data.frame(id = Tt$id, time = time, event = event, sex = Tt$sex_numeric, age = Tt$age, BMI = Tt$BMI,
                     ethnic_group = Tt$ethnic_group, R), file.path(OUT, "UKB_testset_predictions.csv"))
if (nzchar(Sys.getenv("T2D9_SAVE_PRED_ONLY"))) quit(save = "no")

one <- function(idx) {
  km <- fit_censor_km(time[idx], event[idx])
  m <- t(sapply(colnames(R), function(k) comparison_metrics(time[idx], event[idx], R[idx, k], t0, km)))
  list(m = m, d = sweep(m, 2, m["DeepSurv", ], "-"))
}
pt <- one(seq_along(time))
bs <- par_lapply(seq_len(N_BOOT), function(b) { set.seed(SEED + b); one(sample.int(length(time), replace = TRUE)) })
bm <- simplify2array(lapply(bs, `[[`, "m")); bd <- simplify2array(lapply(bs, `[[`, "d"))
tab <- bind_rows(lapply(rownames(pt$m), function(k) bind_rows(lapply(colnames(pt$m), function(v) data.frame(
  Method = k, Metric = v, Estimate = pt$m[k, v], Lower_95 = quantile(bm[k, v, ], .025, na.rm = TRUE), Upper_95 = quantile(bm[k, v, ], .975, na.rm = TRUE),
  Diff_vs_DeepSurv = pt$d[k, v], Diff_L95 = quantile(bd[k, v, ], .025, na.rm = TRUE), Diff_U95 = quantile(bd[k, v, ], .975, na.rm = TRUE))))))
write_csv(tab, file.path(OUT, "UKB_internal_validation_testset.csv"))

# 公平性亚组（T 集）
grp <- list(
  Sex = ifelse(Tt$sex_numeric == 1, "Men", "Women"),
  Age = cut(Tt$age, c(-Inf, 50, 60, Inf), right = FALSE, labels = c("<50", "50-59", ">=60")),
  BMI = cut(Tt$BMI, c(-Inf, 25, 30, Inf), right = FALSE, labels = c("<25", "25-29.9", ">=30")),
  Ethnicity = ifelse(Tt$ethnic_group == "White", "White", "Non-White")
)
sub <- bind_rows(lapply(names(grp), function(g) bind_rows(lapply(sort(unique(as.character(grp[[g]]))), function(l) {
  idx <- which(as.character(grp[[g]]) == l)
  bind_rows(lapply(colnames(R), function(k) {
    v <- tryCatch(comparison_metrics(time[idx], event[idx], R[idx, k], t0), error = function(e) NULL)
    if (is.null(v)) return(NULL)
    data.frame(Subgroup = g, Level = l, N = length(idx), Events_5y = sum(event[idx] == 1 & time[idx] <= t0), Method = k, t(v))
  }))
}))))
write_csv(sub, file.path(OUT, "UKB_testset_subgroups.csv"))
options(width = 200)
print(tab %>% filter(Metric %in% c("C_index", "Calibration_slope", "OE_ratio")) %>%
        mutate(v = sprintf("%.3f (%.3f-%.3f)", Estimate, Lower_95, Upper_95)) %>% select(Method, Metric, v) %>%
        tidyr::pivot_wider(names_from = Metric, values_from = v))
