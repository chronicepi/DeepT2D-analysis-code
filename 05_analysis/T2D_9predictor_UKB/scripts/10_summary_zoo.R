# 第10步：汇总模型比较（UKB 测试集）、全部模型的外部验证与迁移学习结果
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
library(ggplot2)
OUT <- file.path(OUTPUT_ROOT, "10_summary")
dir.create(OUT, showWarnings = FALSE)
fmt <- function(e, l, u, d = 3) ifelse(is.finite(l), sprintf(paste0("%.", d, "f (%.", d, "f–%.", d, "f)"), e, l, u), sprintf(paste0("%.", d, "f"), e))
MODEL_ORDER <- c("SimpleCox", "Ensemble", "SplineIntCox", "XGBoostCox", "DeepSurv", "CoxSE", "SuperLearner")

# 1. 外部验证（冻结模型）：主分析与区间删失并列
rd <- function(dir) read_csv(file.path(OUTPUT_ROOT, dir, "ALL_metrics_with_95CI.csv"), show_col_types = FALSE)
ext <- bind_rows(rd("07_external_zoo_midpoint") %>% mutate(Analysis = "Midpoint"),
                 rd("08_external_zoo_interval") %>% mutate(Analysis = "Interval-censored"))
key <- c("C_index", "AUC_t0", "Brier_t0", "Calibration_slope_t0", "CIL_t0", "OE_ratio")
tab_frozen <- ext %>% filter(Method == "A_Frozen", Metric %in% key) %>%
  mutate(Value = fmt(Estimate, Lower_95, Upper_95, ifelse(Metric == "Brier_t0", 4, 3))) %>%
  select(Analysis, Cohort, Horizon_years, Model, Metric, Value) %>%
  pivot_wider(names_from = Metric, values_from = Value) %>%
  arrange(desc(Analysis), match(Cohort, EXTERNAL_COHORTS), match(Model, MODEL_ORDER))
write_csv(tab_frozen, file.path(OUT, "Table_external_frozen_all_models.csv"))

# 2. 重校准后的校准（中点法）：基线重校准 / 完全重校准
tab_recal <- ext %>% filter(Analysis == "Midpoint", Metric %in% c("Calibration_slope_t0", "CIL_t0", "OE_ratio", "Brier_t0")) %>%
  mutate(Value = fmt(Estimate, Lower_95, Upper_95, 3)) %>%
  select(Cohort, Model, Method, Metric, Value) %>%
  pivot_wider(names_from = Metric, values_from = Value) %>%
  arrange(match(Cohort, EXTERNAL_COHORTS), match(Model, MODEL_ORDER), Method)
write_csv(tab_recal, file.path(OUT, "Table_external_recalibration.csv"))

# 3. 与 Simple Cox 的配对差异
pr <- bind_rows(
  read_csv(file.path(OUTPUT_ROOT, "07_external_zoo_midpoint", "ALL_paired_vs_SimpleCox_95CI.csv"), show_col_types = FALSE) %>% mutate(Analysis = "Midpoint"),
  read_csv(file.path(OUTPUT_ROOT, "08_external_zoo_interval", "ALL_paired_vs_SimpleCox_95CI.csv"), show_col_types = FALSE) %>% mutate(Analysis = "Interval-censored")
) %>% filter(Metric %in% c("Delta_C_index", "Delta_AUC_t0", "Delta_Brier_t0")) %>%
  mutate(Value = fmt(Estimate, Lower_95, Upper_95, 4)) %>%
  select(Analysis, Cohort, Model, Metric, Value) %>% pivot_wider(names_from = Metric, values_from = Value)
write_csv(pr, file.path(OUT, "Table_external_paired_vs_SimpleCox.csv"))

# 4. 迁移学习
tr_path <- file.path(OUTPUT_ROOT, "09_transfer_learning", "ALL_transfer_metrics_with_95CI.csv")
if (file.exists(tr_path)) {
  tr <- read_csv(tr_path, show_col_types = FALSE) %>%
    filter(Metric %in% c("C_index", "AUC_t0", "Brier_t0", "Calibration_slope_t0", "OE_ratio")) %>%
    mutate(Value = fmt(Estimate, Lower_95, Upper_95, 3)) %>%
    select(Cohort, Horizon_years, Method, Metric, Value) %>% pivot_wider(names_from = Metric, values_from = Value)
  wf <- read_csv(file.path(OUTPUT_ROOT, "09_transfer_learning", "ALL_within_fold_cindex.csv"), show_col_types = FALSE)
  tr <- left_join(tr, wf %>% transmute(Cohort, Method, C_within_fold = sprintf("%.3f (SD %.3f)", C_index_mean_within_fold, SD)),
                  by = c("Cohort", "Method"))
  write_csv(tr, file.path(OUT, "Table_transfer_learning.csv"))
}

# 5. 图：外部 C-index 与校准斜率（冻结，中点法）
fp <- ext %>% filter(Method == "A_Frozen", Metric %in% c("C_index", "Calibration_slope_t0"), Analysis == "Midpoint") %>%
  mutate(Model = factor(model_label(Model), levels = model_label(MODEL_ORDER)),
         Cohort = factor(Cohort, levels = rev(EXTERNAL_COHORTS)),
         Metric = recode(Metric, C_index = "C-index (frozen)", Calibration_slope_t0 = "Calibration slope (frozen)"))
p <- ggplot(fp, aes(Estimate, Cohort, colour = Model)) +
  geom_vline(data = data.frame(Metric = "Calibration slope (frozen)", x = 1), aes(xintercept = x),
             colour = "grey50", linetype = 2) +
  geom_errorbar(aes(xmin = Lower_95, xmax = Upper_95), width = .3, orientation = "y", position = position_dodge(width = .75)) +
  geom_point(size = 1.8, position = position_dodge(width = .75)) +
  facet_wrap(~Metric, scales = "free_x") +
  scale_colour_manual(values = MODEL_COLOURS) +
  labs(x = "Estimate (95% bootstrap CI)", y = NULL, colour = NULL) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(OUT, "Figure_external_cindex_calslope_by_model.png"), p, width = 11, height = 7, dpi = 300)
ggsave(file.path(OUT, "Figure_external_cindex_calslope_by_model.pdf"), p, width = 11, height = 7)

# 6. UKB 测试集比较（复制过来便于查阅）
bt <- file.path(OUTPUT_ROOT, "model_benchmark", "benchmark_UKB_test_results.csv")
if (file.exists(bt)) file.copy(bt, file.path(OUT, "Table_UKB_test_benchmark.csv"), overwrite = TRUE)
options(width = 250)
print(tab_frozen %>% filter(Analysis == "Midpoint") %>% select(Cohort, Model, C_index, Calibration_slope_t0, OE_ratio), n = Inf)
message("汇总完成：", OUT)
