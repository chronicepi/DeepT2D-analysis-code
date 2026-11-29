# 第32步：UKB 三层内部验证划分
#   层级1 地理：英格兰训练 → 苏格兰+威尔士验证（主要内部验证）
#   层级2 随机：英格兰内 10 次 70/30 随机划分（按事件分层）
#   层级3 中心：英格兰评估中心按人数均衡分为 5 组，每次留出 1 组
# 输出 results/32_DeepT2D/ukb_dev_data.csv（预测变量、时间、事件、国家、中心、各划分标记 train/test）
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "32_DeepT2D"); dir.create(OUT, showWarnings = FALSE)
u <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))$data
s <- readRDS(file.path(PATHS$ukb_dir, "ukb_socdem.rds"))
s <- data.frame(id = as.character(s$f.eid), country = as.character(s$assessment_country), centre = as.character(s$assessment_centre_name))
d <- u %>% transmute(id = as.character(id), across(all_of(PREDICTORS)), time = diabetes_survival_time, event = diabetes_event) %>%
  left_join(s, by = "id")
stopifnot(!any(is.na(d$country)))
set.seed(SEED)
d$tier1 <- ifelse(d$country == "England", "train", "test")
eng <- which(d$country == "England")
for (k in 1:10) {
  v <- rep(NA_character_, nrow(d))
  for (ev in 0:1) {
    idx <- eng[d$event[eng] == ev]
    te <- sample(idx, round(0.3 * length(idx)))
    v[idx] <- "train"; v[te] <- "test"
  }
  d[[sprintf("rand%02d", k)]] <- v
}
# 英格兰中心按人数从大到小依次放入当前人数最少的组（贪心均衡）
cs <- sort(table(d$centre[eng]), decreasing = TRUE)
grp <- setNames(integer(length(cs)), names(cs)); tot <- numeric(5)
for (cn in names(cs)) { g <- which.min(tot); grp[cn] <- g; tot[g] <- tot[g] + cs[cn] }
for (g in 1:5) {
  v <- rep(NA_character_, nrow(d)); v[eng] <- ifelse(grp[d$centre[eng]] == g, "test", "train")
  d[[sprintf("centre%d", g)]] <- v
}
write_csv(d, file.path(OUT, "ukb_dev_data.csv"))
write_csv(data.frame(centre = names(grp), group = grp, n = as.integer(cs)), file.path(OUT, "centre_groups.csv"))
summ <- bind_rows(lapply(grep("^(tier1|rand|centre)", names(d), value = TRUE), function(sp) {
  data.frame(split = sp, n_train = sum(d[[sp]] == "train", na.rm = TRUE), n_test = sum(d[[sp]] == "test", na.rm = TRUE),
             ev5_test = sum(d$event == 1 & d$time <= 5 & d[[sp]] %in% "test"))
}))
write_csv(summ, file.path(OUT, "split_summary.csv")); print(summ)
print(data.frame(centre = names(grp), group = grp, n = as.integer(cs)))
