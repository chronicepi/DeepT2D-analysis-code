# 第36步：UKB 中 QDiabetes / Cambridge 所需、此前缺失或无效的变量（基线自报用药 20003、非癌症疾病 20002）
#   口服/全身糖皮质激素（替代原项目无效的类固醇变量）、他汀、第二代抗精神病药、精神分裂症或双相障碍、多囊卵巢综合征
#   糖皮质激素只取明确为全身用药的编码：外用复方与单列 hydrocortisone/betamethasone（多为外用）不计入
source(file.path("R", "load_all.R"), encoding = "UTF-8")
UKBD <- Sys.getenv("T2D9_UKB_STRUCTURED_DIR", unset = "")
if (!nzchar(UKBD) || !dir.exists(UKBD)) {
  stop("Set T2D9_UKB_STRUCTURED_DIR to the UK Biobank structured data directory.")
}
codes <- list(
  ster = c(1140868364, 1140874816, 1140874930, 1140874936, 1140874944, 1140874956, 1140874976, 1140874978,
           1140884704, 1140910634, 1141145782, 1141157402, 1141173346),
  stat = c(1140861958, 1140861970, 1140864592, 1140881748, 1140888594, 1140888648, 1141146138, 1141146234, 1141192410,
           1141192414, 1141200040),
  apsy = c(1140867420, 1140867444, 1140882320, 1140927956, 1140928916, 1141152848, 1141152860, 1141153490, 1141167976,
           1141169714, 1141177762, 1141184742, 1141195974, 1141202024))
med <- readRDS(file.path(UKBD, "assessment_centre", "100075_medications.rds"))
mc <- as.matrix(med[, grep("^p20003_i0_", names(med))])
cond <- readRDS(file.path(UKBD, "assessment_centre", "100074_medical_conditions.rds"))
cc <- as.matrix(cond[, grep("^p20002_i0_", names(cond))])
has <- function(M, v) as.integer(rowSums(matrix(M %in% v, nrow = nrow(M)), na.rm = TRUE) > 0)
out <- data.frame(id = as.character(med$eid), steroids_valid = has(mc, codes$ster), statins = has(mc, codes$stat),
                  atypical_antipsychotics = has(mc, codes$apsy))
out <- out %>% left_join(data.frame(id = as.character(cond$eid), severe_mental_illness = has(cc, c(1289, 1291)), pcos = has(cc, 1350)), by = "id")
dir.create(file.path(OUTPUT_ROOT, "32_DeepT2D"), showWarnings = FALSE)
saveRDS(out, file.path(OUTPUT_ROOT, "32_DeepT2D", "ukb_qdiabetes_extra_vars.rds"))
print(colSums(out[, -1], na.rm = TRUE))
