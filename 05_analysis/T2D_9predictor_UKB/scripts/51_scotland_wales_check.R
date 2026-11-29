# 苏格兰和威尔士风险被低估的原因：按国家比较初级保健数据关联比例与 E11 首次诊断来源
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) { f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); root <- normalizePath(file.path(dirname(f), "..")) }
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
UKBD <- Sys.getenv("T2D9_UKB_STRUCTURED_DIR", unset = "")
if (!nzchar(UKBD) || !dir.exists(UKBD)) {
  stop("Set T2D9_UKB_STRUCTURED_DIR to the UK Biobank structured data directory.")
}
UD <- file.path(UKBD, "health_outcomes")
fo <- readRDS(file.path(UD, "1712_first_occurrences.rds")); pc <- readRDS(file.path(UD, "3000_primary_care.rds"))
cat("E11 列：", grep("130708|130709", names(fo), value = TRUE), "\n")
ukb <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))$data
dev <- read_csv(file.path(OUTPUT_ROOT, "32_DeepT2D", "ukb_dev_data.csv"), show_col_types = FALSE, col_types = cols(id = col_character(), .default = col_guess()))
ukb$country <- ifelse(dev$tier1[match(ukb$id, dev$id)] == "train", "England", "Scotland and Wales")
ukb$gp_linked <- !is.na(pc$p42040[match(ukb$id, as.character(pc$eid))])
src <- fo$p130709[match(ukb$id, as.character(fo$eid))]
ukb$src <- ifelse(ukb$diabetes_event == 1, as.character(src), NA)
ev5 <- ukb$diabetes_event == 1 & ukb$diabetes_survival_time <= 5
out <- ukb %>% group_by(country) %>% summarise(n = n(), gp_linked_pct = 100 * mean(gp_linked),
  risk5_all = 100 * km_risk(diabetes_survival_time, diabetes_event, 5),
  risk5_gp = 100 * km_risk(diabetes_survival_time[gp_linked], diabetes_event[gp_linked], 5),
  risk5_nogp = 100 * km_risk(diabetes_survival_time[!gp_linked], diabetes_event[!gp_linked], 5))
print(as.data.frame(out))
print(ukb %>% filter(ev5) %>% count(country, src) %>% group_by(country) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% as.data.frame())
write_csv(out, file.path(OUTPUT_ROOT, "41_revision", "scotland_wales_linkage.csv"))
write_csv(ukb %>% filter(ev5) %>% count(country, src) %>% group_by(country) %>% mutate(pct = 100 * n / sum(n)), file.path(OUTPUT_ROOT, "41_revision", "scotland_wales_outcome_source.csv"))
