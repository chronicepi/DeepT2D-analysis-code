# 第34步：3R 中 Refine 作用对象的预设决策（只用 UKB，在任何外部数据分析之前）
#   英格兰训练的 DeepT2D（层级1）应用于苏格兰+威尔士；在该人群内 5 折交叉拟合比较：
#     3R-raw（校正 9 个原始预测变量）vs 3R-components（校正 DeepT2D 各变量分量 f_j 与交互分量 g）
#   预设规则：3R-components 的交叉拟合 C-index 至少高 0.001 且校准斜率在 0.9–1.1 内才采用，否则用 raw（更简单）。
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
DT <- file.path(OUTPUT_ROOT, "32_DeepT2D")
dev <- read_csv(file.path(DT, "ukb_dev_data.csv"), show_col_types = FALSE, col_types = cols(id = col_character(), .default = col_guess()))
sc <- read_csv(file.path(DT, "split_scores", "tier1.csv"), show_col_types = FALSE, col_types = cols(id = col_character(), part = col_character(), .default = col_double()))
tr <- dev %>% filter(tier1 == "train") %>% inner_join(sc %>% filter(part == "train"), by = "id")
te <- dev %>% filter(tier1 == "test") %>% inner_join(sc %>% filter(part == "test"), by = "id") %>%
  mutate(diabetes_survival_time = time, diabetes_event = event)
cal <- coxph(Surv(tr$time, tr$event) ~ tr$score)
map <- list(beta = coef(cal)[1], basehaz = basehaz(cal, centered = FALSE)[, c("time", "hazard")])
comp_cols <- grep("^(f_|g$)", names(te), value = TRUE)
inputs <- list(
  raw = list(score = te$score, map = map, X = design_matrix(te, PREDICTORS)),
  components = list(score = te$score, map = map, X = as.matrix(te[, comp_cols]))
)
co <- list(data = te, name = "UKB_Scotland_Wales")
cf <- crossfit_all_methods(co, inputs)
res <- evaluate_comparison(cf, "UKB_Scotland_Wales", 200L) %>% filter(Strategy %in% c("S2", "S7"), Metric %in% c("C_index", "Calibration_slope", "OE_ratio"))
res$Method <- ifelse(res$Strategy == "S2", "S2 (reference)", paste0("3R-", res$Method))
res <- res %>% distinct(Method, Metric, .keep_all = TRUE)
write_csv(res, file.path(DT, "refine_mode_decision_metrics.csv"))
g <- function(m, k) res$Estimate[res$Method == m & res$Metric == k]
dc <- g("3R-components", "C_index") - g("3R-raw", "C_index")
slope_ok <- abs(g("3R-components", "Calibration_slope") - 1) <= 0.1
choice <- if (dc >= 0.001 && slope_ok) "components" else "raw"
writeLines(c(sprintf("dC(components - raw) = %.4f; components slope = %.3f", dc, g("3R-components", "Calibration_slope")),
             sprintf("REFINE_MODE = %s", choice)), file.path(DT, "refine_mode_decision.txt"))
print(res %>% select(Method, Metric, Estimate, Lower_95, Upper_95)); message("REFINE_MODE = ", choice)
