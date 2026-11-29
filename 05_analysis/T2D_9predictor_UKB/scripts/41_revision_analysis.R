root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
source(file.path(root, "R", "10_published_scores.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "41_revision"); dir.create(OUT, showWarnings = FALSE)
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
NB <- env_int("T2D9_N_BOOT", 20L)
COMP5 <- c("QDiabetes", "QDiabetesC", "TOPICS6", "ARIC", "FOS", "CDRS", "NCDRS")
PUB <- paste0(COMP5, "_published")
CN <- c("DFTJ_2013", "CHNS_2009", "CHARLS_2011")
SDIR <- file.path(OUTPUT_ROOT, "32_DeepT2D", "england_model", "scores")

# ---------- 英格兰模型分数与 5 年风险映射（只用英格兰训练集） ----------
dev <- read_csv(file.path(OUTPUT_ROOT, "32_DeepT2D", "ukb_dev_data.csv"), show_col_types = FALSE,
                col_types = cols(id = col_character(), .default = col_guess())) %>% select(id, tier1)
read_sc <- function(nm) read_csv(file.path(SDIR, paste0(nm, "_scores.csv")), show_col_types = FALSE,
                                 col_types = cols(id = col_character(), score = col_double()))
SC <- setNames(lapply(c("UKB", EXTERNAL_COHORTS), read_sc), c("UKB", EXTERNAL_COHORTS))
ukb <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))$data
ukb$tier1 <- dev$tier1[match(ukb$id, dev$id)]
ukb$score <- SC$UKB$score[match(ukb$id, SC$UKB$id)]
eng <- ukb %>% filter(tier1 == "train")
fit_map <- function(time, event, s) {
  cal <- coxph(Surv(time, event) ~ s)
  list(beta = as.numeric(coef(cal)[1]), basehaz = basehaz(cal, centered = FALSE)[, c("time", "hazard")])
}
MAP_UK <- fit_map(eng$diabetes_survival_time, eng$diabetes_event, eng$score)
message(sprintf("英格兰模型：训练 n=%d；Cox(score) beta=%.3f；5 年基线累积风险 %.4f",
                nrow(eng), MAP_UK$beta, basehaz_at(MAP_UK$basehaz, 5)))

# 血糖类对照模型：只用 HbA1c；HbA1c + 血糖（自然样条，df=3），在英格兰开发数据中拟合后固定
suppressPackageStartupMessages(library(splines))
GLY_LIM <- lapply(c(glycated_haemoglobin = "glycated_haemoglobin", glucose = "glucose"), function(v) quantile(eng[[v]], c(.005, .995)))
gclip <- function(d) { for (v in names(GLY_LIM)) d[[v]] <- pmin(pmax(d[[v]], GLY_LIM[[v]][1]), GLY_LIM[[v]][2]); d }
engc <- gclip(eng)
FIT_GLY <- list(HbA1c = coxph(Surv(diabetes_survival_time, diabetes_event) ~ ns(glycated_haemoglobin, df = 3), data = engc),
                HbA1cGlucose = coxph(Surv(diabetes_survival_time, diabetes_event) ~ ns(glycated_haemoglobin, df = 3) + ns(glucose, df = 3), data = engc))
BH_GLY <- lapply(FIT_GLY, function(f) basehaz(f, centered = FALSE)[, c("time", "hazard")])
gly_risks <- function(d, t0) {
  dc <- gclip(as.data.frame(d))
  setNames(lapply(names(FIT_GLY), function(k) risk_from_mapping(predict(FIT_GLY[[k]], newdata = dc, type = "lp", reference = "zero"), 1, BH_GLY[[k]], t0)),
           paste0(names(FIT_GLY), "|glycaemic"))
}

# 九变量 Cox 对照模型（区分“变量选择”与“神经网络”的贡献）：与 DeepT2D 同样九个预测变量、同一英格兰训练集
#   Cox9Linear：九变量线性项；Cox9Spline：八个连续变量各用自然样条（df=3）+ 性别；连续变量按英格兰 0.5/99.5 百分位截尾后固定
CONT9 <- setdiff(PREDICTORS, "sex_numeric")
C9_LIM <- lapply(setNames(CONT9, CONT9), function(v) quantile(eng[[v]], c(.005, .995)))
c9clip <- function(d) { d <- as.data.frame(d); for (v in CONT9) d[[v]] <- pmin(pmax(d[[v]], C9_LIM[[v]][1]), C9_LIM[[v]][2]); d }
engc9 <- c9clip(eng)
FIT_C9 <- list(
  Cox9Linear = coxph(as.formula(paste("Surv(diabetes_survival_time, diabetes_event) ~", paste(PREDICTORS, collapse = " + "))), data = engc9),
  Cox9Spline = coxph(as.formula(paste("Surv(diabetes_survival_time, diabetes_event) ~ sex_numeric +",
                                      paste0("ns(", CONT9, ", df = 3)", collapse = " + "))), data = engc9))
BH_C9 <- lapply(FIT_C9, function(f) basehaz(f, centered = FALSE)[, c("time", "hazard")])
cox9_risks <- function(d, t0) {
  dc <- c9clip(d)
  setNames(lapply(names(FIT_C9), function(k) risk_from_mapping(predict(FIT_C9[[k]], newdata = dc, type = "lp", reference = "zero"), 1, BH_C9[[k]], t0)),
           paste0(names(FIT_C9), "|cox9"))
}
write_csv(data.frame(Term = names(coef(FIT_C9$Cox9Linear)), HR = exp(coef(FIT_C9$Cox9Linear)),
                     Lower_95 = exp(confint(FIT_C9$Cox9Linear)[, 1]), Upper_95 = exp(confint(FIT_C9$Cox9Linear)[, 2])),
          file.path(OUT, "cox9_linear_england_HR.csv"))

# UKB 对比变量与原发表评分；原发表评分的风险映射也只在英格兰拟合
ud <- prepare_comparator_data(ukb, load_comparator_covariates("UKB"), COHORT_AVAIL$UKB)
ud <- ud %>% filter(if_all(all_of(intersect(COHORT_AVAIL$UKB, names(ud))), ~ !is.na(.x)))
ud$tier1 <- ukb$tier1[match(ud$id, ukb$id)]; ud$score <- ukb$score[match(ud$id, ukb$id)]
ps_ukb <- published_scores(ud, "UKB")
isE <- ud$tier1 == "train"
MAP_PUB <- setNames(lapply(PUB, function(p) fit_map(ud$diabetes_survival_time[isE], ud$diabetes_event[isE], ps_ukb[[p]][isE])), PUB)
saveRDS(MAP_PUB$TOPICS6_published,file.path(OUT,"TOPICS6_england_risk_mapping.rds"))
write_csv(data.frame(Training_N=sum(isE),Slope=MAP_PUB$TOPICS6_published$beta,Baseline_cumhaz_4y=basehaz_at(MAP_PUB$TOPICS6_published$basehaz,4),Baseline_cumhaz_5y=basehaz_at(MAP_PUB$TOPICS6_published$basehaz,5)),file.path(OUT,"TOPICS6_england_risk_mapping.csv"))

# 时限后截尾：未发病者的时间设为略大于 t0，保证 IPCW 在 t0 可用
TRUNC <- FALSE   # 主分析：C 统计量用全部随访（与更新分析一致）；10 年分析与中国版本拟合时截尾
truncate_at <- function(time, event, t0, force = FALSE) {
  if (!TRUNC && !force) return(list(time = time, event = as.integer(event)))
  list(time = ifelse(time > t0, t0 + 1e-3, time), event = as.integer(event == 1 & time <= t0))
}

# 以 key → 风险 的列表构造 evaluate_comparison 所需对象
make_cf <- function(d, risks, t0) {
  tr <- truncate_at(d$diabetes_survival_time, d$diabetes_event, t0)
  p <- bind_rows(lapply(names(risks), function(k) {
    mk <- strsplit(k, "\\|")[[1]]
    data.frame(Method = mk[1], Strategy = mk[2], row = seq_len(nrow(d)), risk = risks[[k]],
               id = as.character(d$id), time = tr$time, event = tr$event)
  }))
  list(preds = p, t0 = t0)
}
pub_risks <- function(d, nm, t0) {
  ps <- published_scores(d, nm)
  setNames(lapply(PUB, function(p) risk_from_mapping(ps[[p]], MAP_PUB[[p]]$beta, MAP_PUB[[p]]$basehaz, t0)),
           paste0(sub("_published", "", PUB), "|published"))
}
uk_risk <- function(d, nm, t0) {
  s <- SC[[nm]]$score[match(as.character(d$id), SC[[nm]]$id)]
  risk_from_mapping(s, MAP_UK$beta, MAP_UK$basehaz, t0)
}
save_preds <- function(cf, nm) {
  dir.create(file.path(OUT, nm), showWarnings = FALSE)
  write_csv(cf$preds %>% select(id, time, event, Method, Strategy, risk), file.path(OUT, nm, "predictions.csv"))
}

res <- list()
# ---------- (A) 苏格兰+威尔士 ----------
REFERENCE_METHOD <- "DeepT2D|UK"
te <- ud %>% filter(tier1 == "test"); pub_te <- ps_ukb[ud$tier1 == "test", ]
t0 <- 5
cf <- make_cf(te, c(list(`DeepT2D|UK` = risk_from_mapping(te$score, MAP_UK$beta, MAP_UK$basehaz, t0)),
                    setNames(lapply(PUB, function(p) risk_from_mapping(pub_te[[p]], MAP_PUB[[p]]$beta, MAP_PUB[[p]]$basehaz, t0)),
                             paste0(COMP5, "|published")), gly_risks(te, t0), cox9_risks(te, t0)), t0)
save_preds(cf, "UKB_Scotland_Wales")
res$UKB <- evaluate_comparison(cf, "UKB_Scotland_Wales", NB)
te_full <- ukb %>% filter(tier1 == "test")
trf <- truncate_at(te_full$diabetes_survival_time, te_full$diabetes_event, 5)
message(sprintf("苏格兰+威尔士全部 %d 人：C=%.4f；共同样本 %d 人", nrow(te_full),
                calc_cindex(trf$time, trf$event, te_full$score), nrow(te)))

# ---------- (A) 外部队列：英国模型冻结 + 原发表评分 ----------
COMMON <- setNames(lapply(EXTERNAL_COHORTS, function(nm) readRDS(file.path(CMP, paste0(nm, "_common.rds")))$data), EXTERNAL_COHORTS)
for (nm in c("ELSA_2008", "HRS_2016")) {
  d <- COMMON[[nm]]; t0 <- choose_eval_horizon(d$diabetes_survival_time, d$diabetes_event)
  cf <- make_cf(d, c(list(`DeepT2D|UK` = uk_risk(d, nm, t0)), pub_risks(d, nm, t0), gly_risks(d, t0), cox9_risks(d, t0)), t0)
  save_preds(cf, nm); res[[nm]] <- evaluate_comparison(cf, nm, NB)
  message("== 完成 ", nm)
}

# ---------- (B) 中国版本：3R 一次性更新，留一队列交叉验证 ----------
FULL <- setNames(lapply(CN, function(nm) {
  x <- readRDS(file.path(DIRS$cohorts, paste0(nm, ".rds")))$data
  x$score <- SC[[nm]]$score[match(x$id, SC[[nm]]$id)]; x$cohort <- nm; x
}), CN)
fit_china <- function(train, seed = SEED) {
  tr <- truncate_at(train$diabetes_survival_time, train$diabetes_event, 5, force = TRUE)   # 只用 5 年内信息生成 5 年模型
  X <- as.matrix(train[, PREDICTORS]); mu <- colMeans(X); sdv <- apply(X, 2, sd)
  Z <- sweep(sweep(X, 2, mu), 2, sdv, "/")
  XS <- cbind(score = train$score, Z); y <- Surv(tr$time, tr$event)
  set.seed(seed)
  cv <- suppressWarnings(glmnet::cv.glmnet(XS, y, family = "cox", alpha = EN_ALPHA_TRANSFER, nfolds = 5, type.measure = "C",
                                           standardize = FALSE, penalty.factor = c(0, rep(1, ncol(Z)))))
  b <- as.numeric(coef(cv, s = "lambda.min")); names(b) <- colnames(XS)
  lp <- as.numeric(XS %*% b)
  g <- coef(coxph(y ~ train$score))[1]
  list(b = b, mu = mu, sd = sdv, basehaz = cox_basehaz_offset(tr$time, tr$event, lp),
       recal = list(g = unname(g), basehaz = cox_basehaz_offset(tr$time, tr$event, g * train$score)), n = nrow(train), events = sum(tr$event))
}
predict_china <- function(m, d, t0, recal = FALSE) {
  if (recal) return(risk_from_mapping(m$recal$g * d$score, 1, m$recal$basehaz, t0))
  Z <- sweep(sweep(as.matrix(d[, PREDICTORS]), 2, m$mu), 2, m$sd, "/")
  risk_from_mapping(as.numeric(cbind(score = d$score, Z) %*% m$b), 1, m$basehaz, t0)
}
REFERENCE_METHOD <- "DeepT2D|China"
loco_coef <- list()
for (h in CN) {
  m <- fit_china(bind_rows(FULL[setdiff(CN, h)]))
  loco_coef[[h]] <- data.frame(Held_out = h, Term = names(m$b), Coef = m$b)
  d <- COMMON[[h]]; d$score <- SC[[h]]$score[match(d$id, SC[[h]]$id)]
  t0 <- choose_eval_horizon(d$diabetes_survival_time, d$diabetes_event)
  cf <- make_cf(d, c(list(`DeepT2D|China` = predict_china(m, d, t0), `DeepT2D|ChinaRecal` = predict_china(m, d, t0, TRUE),
                          `DeepT2D|UK` = uk_risk(d, h, t0)), pub_risks(d, h, t0), gly_risks(d, t0), cox9_risks(d, t0)), t0)
  save_preds(cf, h); res[[h]] <- evaluate_comparison(cf, h, NB)
  message("== 完成中国留一验证：", h)
}
write_csv(bind_rows(loco_coef), file.path(OUT, "china_version_loco_coefficients.csv"))

# 最终中国版本（三个中国队列合并）与英国模型的参数对照
final <- fit_china(bind_rows(FULL))
saveRDS(final, file.path(OUT, "DeepT2D_China_final.rds"))
jsonlite::write_json(list(score_slope = unname(final$b["score"]), predictor_correction_per_SD = as.list(final$b[PREDICTORS]),
                          predictor_mean = as.list(final$mu), predictor_sd = as.list(final$sd),
                          baseline_cumhaz_5y = basehaz_at(final$basehaz, 5), n = final$n, events_5y = final$events),
                     file.path(OUT, "DeepT2D_China_final.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)
all_cn <- bind_rows(FULL); lp_uk <- MAP_UK$beta * all_cn$score; lp_cn <- cbind(score = all_cn$score,
  sweep(sweep(as.matrix(all_cn[, PREDICTORS]), 2, final$mu), 2, final$sd, "/")) %*% final$b
param <- data.frame(Parameter = c("Score slope (relative to UK model)", paste0(PREDICTORS, " correction per SD"),
                                  "Baseline cumulative hazard at 5 years", "Mean predicted 5 year risk in Chinese cohorts, %"),
                    UK_model = c(1, rep(0, length(PREDICTORS)), basehaz_at(MAP_UK$basehaz, 5),
                                 100 * mean(risk_from_mapping(all_cn$score, MAP_UK$beta, MAP_UK$basehaz, 5))),
                    China_version = c(final$b["score"] / MAP_UK$beta, final$b[PREDICTORS], basehaz_at(final$basehaz, 5),
                                      100 * mean(risk_from_mapping(as.numeric(lp_cn), 1, final$basehaz, 5))))
write_csv(param, file.path(OUT, "uk_vs_china_parameters.csv"))

ALL <- bind_rows(res); write_csv(ALL, file.path(OUT, "revision_metrics_with_95CI.csv"))

# ---------- (D1) 临床效用：前 20% 病例捕获；模型决策曲线 ----------
screen_stats <- function(z, flag) {
  n <- length(flag); tp <- sum(z$w * (z$y == 1L) * flag) / n; fp <- sum(z$w * (z$y == 0L) * flag) / n
  cases <- sum(z$w * (z$y == 1L)) / n
  c(Sensitivity = tp / cases, PPV = tp / (tp + fp), Cases_per_1000 = 1000 * tp)
}
util <- list(); dca <- list()
for (nm in c("UKB_Scotland_Wales", "ELSA_2008", "HRS_2016", CN)) {
  p <- read_csv(file.path(OUT, nm, "predictions.csv"), show_col_types = FALSE, col_types = cols(id = col_character())) %>%
    mutate(Key = paste(Method, Strategy, sep = "|"))
  main <- if (nm %in% CN) "DeepT2D|China" else "DeepT2D|UK"
  keys <- unique(p$Key); base <- p %>% filter(Key == main)
  R <- sapply(keys, function(k) { z <- p[p$Key == k, ]; z$risk[match(base$id, z$id)] })
  time <- base$time; event <- base$event; t0 <- choose_eval_horizon(time, event)
  thr <- seq(0.005, 0.20, by = 0.005)
  for (k in keys) dca[[length(dca) + 1]] <- data.frame(Cohort = nm, Model = k, Threshold = thr, Net_benefit = net_benefit_ipcw(time, event, R[, k], thr, t0))
  dca[[length(dca) + 1]] <- data.frame(Cohort = nm, Model = "Treat all", Threshold = thr, Net_benefit = net_benefit_ipcw(time, event, rep(1, length(time)), thr, t0))
  one <- function(idx) {
    zz <- ipcw_binary_data(time[idx], event[idx], t0)
    out <- numeric()
    for (k in keys) {
      out[paste0("Top20_sensitivity|", k)] <- screen_stats(zz, R[idx, k] >= quantile(R[idx, k], 0.8))[["Sensitivity"]]
    }
    out
  }
  pt <- one(seq_along(time))
  bs <- simplify2array(par_lapply(seq_len(NB), function(b) { set.seed(SEED + b); one(sample.int(length(time), replace = TRUE)) }))
  util[[nm]] <- data.frame(Cohort = nm, Horizon_years = t0, Metric = names(pt), Estimate = pt,
                           Lower_95 = apply(bs, 1, quantile, .025, na.rm = TRUE), Upper_95 = apply(bs, 1, quantile, .975, na.rm = TRUE))
}
write_csv(bind_rows(util), file.path(OUT, "clinical_utility.csv"))
write_csv(bind_rows(dca), file.path(OUT, "decision_curves.csv"))

# ---------- (D2) 种族：分组表现；在英格兰模型基础上加入种族是否增加信息 ----------
eth <- list()
for (g in c("White", "South_Asian", "Black", "Chinese", "Other")) {
  z <- te[te$ethnic_group == g, ]; if (sum(z$diabetes_event == 1 & z$diabetes_survival_time <= 5) < 5) next
  tr <- truncate_at(z$diabetes_survival_time, z$diabetes_event, 5)
  eth[[length(eth) + 1]] <- data.frame(Cohort = "UKB_Scotland_Wales", Group = g, N = nrow(z), Events = sum(tr$event),
    Model = c("DeepT2D", COMP5), C = c(calc_cindex(tr$time, tr$event, z$score),
      vapply(PUB, function(p) calc_cindex(tr$time, tr$event, pub_te[[p]][te$ethnic_group == g]), numeric(1))))
}
h <- COMMON$HRS_2016; t0h <- choose_eval_horizon(h$diabetes_survival_time, h$diabetes_event); ph <- published_scores(h, "HRS_2016")
h$score <- SC$HRS_2016$score[match(h$id, SC$HRS_2016$id)]
for (g in unique(h$ethnic_group)) {
  k <- h$ethnic_group == g; tr <- truncate_at(h$diabetes_survival_time[k], h$diabetes_event[k], t0h)
  if (sum(tr$event) < 5) next
  eth[[length(eth) + 1]] <- data.frame(Cohort = "HRS_2016", Group = g, N = sum(k), Events = sum(tr$event), Model = c("DeepT2D", COMP5),
    C = c(calc_cindex(tr$time, tr$event, h$score[k]), vapply(PUB, function(p) calc_cindex(tr$time, tr$event, ph[[p]][k]), numeric(1))))
}
write_csv(bind_rows(eth), file.path(OUT, "ethnicity_subgroups.csv"))
ue <- ud %>% filter(tier1 == "train") %>% mutate(eg = relevel(factor(ethnic_group), "White"))
tr <- truncate_at(ue$diabetes_survival_time, ue$diabetes_event, 5)
fe <- coxph(Surv(tr$time, tr$event) ~ score + eg, data = ue)
eth_add <- data.frame(Term = names(coef(fe)), HR = exp(coef(fe)), Lower_95 = exp(confint(fe)[, 1]), Upper_95 = exp(confint(fe)[, 2]))
lp_eth <- function(d) {   # 线性预测值：score 系数 × 分数 + 种族项（参照白人；未见类别归入 Other）
  cf <- coef(fe); g <- as.character(d$ethnic_group); g[!g %in% levels(ue$eg)] <- "Other"
  add <- cf[paste0("eg", g)]; add[is.na(add)] <- 0
  cf[["score"]] * d$score + add
}
tt <- truncate_at(te$diabetes_survival_time, te$diabetes_event, 5); th <- truncate_at(h$diabetes_survival_time, h$diabetes_event, t0h)
eth_add_c <- data.frame(Cohort = c("UKB_Scotland_Wales", "HRS_2016"),
  C_without = c(calc_cindex(tt$time, tt$event, te$score), calc_cindex(th$time, th$event, h$score)),
  C_with_ethnicity = c(calc_cindex(tt$time, tt$event, lp_eth(te)), calc_cindex(th$time, th$event, lp_eth(h))))
write_csv(eth_add, file.path(OUT, "ethnicity_added_HR.csv")); write_csv(eth_add_c, file.path(OUT, "ethnicity_added_C.csv"))

# ---------- (D4) 苏格兰+威尔士亚组（性别、年龄、BMI、种族）----------
te$sub_sex <- ifelse(te$sex_numeric == 1, "Men", "Women")
te$sub_age <- cut(te$age, c(-Inf, 50, 60, Inf), right = FALSE, labels = c("<50", "50-59", ">=60"))
te$sub_bmi <- cut(te$BMI, c(-Inf, 25, 30, Inf), right = FALSE, labels = c("<25", "25-29.9", ">=30"))
te$sub_eth <- ifelse(te$ethnic_group == "White", "White", "Non-White")
sg <- list()
for (v in c("sub_sex", "sub_age", "sub_bmi", "sub_eth")) for (l in unique(as.character(te[[v]]))) {
  k <- as.character(te[[v]]) == l; tr <- truncate_at(te$diabetes_survival_time[k], te$diabetes_event[k], 5)
  sg[[length(sg) + 1]] <- data.frame(Subgroup = sub("sub_", "", v), Level = l, N = sum(k),
    Events_5y = sum(te$diabetes_event[k] == 1 & te$diabetes_survival_time[k] <= 5), Model = c("DeepT2D", COMP5),
    C = c(calc_cindex(tr$time, tr$event, te$score[k]), vapply(PUB, function(p) calc_cindex(tr$time, tr$event, pub_te[[p]][k]), numeric(1))))
}
write_csv(bind_rows(sg), file.path(OUT, "scotland_wales_subgroups.csv"))

# ---------- (D3) 10 年时限：苏格兰+威尔士、ELSA（英国模型冻结） ----------
TRUNC <- TRUE
ten <- list()
for (nm in c("UKB_Scotland_Wales", "ELSA_2008")) {
  d <- if (nm == "UKB_Scotland_Wales") te else COMMON[[nm]]
  s <- if (nm == "UKB_Scotland_Wales") te$score else SC[[nm]]$score[match(as.character(d$id), SC[[nm]]$id)]
  t10 <- tryCatch(choose_eval_horizon(d$diabetes_survival_time, d$diabetes_event, target = 10), error = function(e) NA)
  if (is.na(t10)) next
  risks <- c(list(`DeepT2D|UK` = risk_from_mapping(s, MAP_UK$beta, MAP_UK$basehaz, t10)),
             if (nm == "UKB_Scotland_Wales") setNames(lapply(PUB, function(p) risk_from_mapping(pub_te[[p]], MAP_PUB[[p]]$beta, MAP_PUB[[p]]$basehaz, t10)), paste0(COMP5, "|published"))
             else pub_risks(d, nm, t10))
  REFERENCE_METHOD <- "DeepT2D|UK"
  ten[[nm]] <- evaluate_comparison(make_cf(d, risks, t10), paste0(nm, "_10y"), NB)
}
write_csv(bind_rows(ten), file.path(OUT, "ten_year_metrics.csv"))

# ---------- 屏幕摘要 ----------
options(width = 220)
print(ALL %>% filter(Metric %in% c("C_index", "OE_ratio", "Calibration_slope")) %>%
        mutate(v = sprintf("%.3f", Estimate), k = paste(Method, Strategy, sep = "|")) %>%
        select(Cohort, Metric, k, v) %>% tidyr::pivot_wider(names_from = k, values_from = v), n = Inf, width = Inf)
print(param)
print(eth_add_c)
