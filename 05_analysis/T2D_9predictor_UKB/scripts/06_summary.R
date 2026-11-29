# 第6步：汇总主分析与敏感性分析结果，输出论文用表和森林图
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
library(ggplot2)

fmt_ci <- function(e, l, u, d = 3) {
  ifelse(is.finite(l), sprintf(paste0("%.", d, "f (%.", d, "f, %.", d, "f)"), e, l, u), sprintf(paste0("%.", d, "f"), e))
}
mid <- read_csv(file.path(DIRS$external_mid, "ALL_metrics_with_95CI.csv"), show_col_types = FALSE) %>%
  mutate(Analysis = "Midpoint (primary)")
int <- read_csv(file.path(DIRS$external_int, "ALL_metrics_with_95CI.csv"), show_col_types = FALSE) %>%
  mutate(Analysis = "Interval-censored (sensitivity)")
key_metrics <- c("C_index", "AUC_t0", "Brier_t0", "CIL_t0", "Calibration_slope_t0", "OE_ratio")

both <- bind_rows(mid, int) %>%
  filter(Method == "A_Frozen", Metric %in% key_metrics) %>%
  mutate(Value = fmt_ci(Estimate, Lower_95, Upper_95, ifelse(Metric == "Brier_t0", 4, 3)),
         Model = MODEL_LABELS[Model], Role = COHORT_ROLE[Cohort])
wide <- both %>%
  dplyr::select(Analysis, Cohort, Role, Horizon_years, Model, Metric, Value) %>%
  pivot_wider(names_from = Metric, values_from = Value) %>%
  arrange(Analysis, match(Cohort, EXTERNAL_COHORTS), Model)
write_csv(wide, file.path(DIRS$summary, "Table2_external_validation_frozen_models.csv"))

pairs <- bind_rows(
  read_csv(file.path(DIRS$external_mid, "ALL_paired_Ensemble_minus_SimpleCox_95CI.csv"), show_col_types = FALSE) %>%
    mutate(Analysis = "Midpoint (primary)"),
  read_csv(file.path(DIRS$external_int, "ALL_paired_Ensemble_minus_SimpleCox_95CI.csv"), show_col_types = FALSE) %>%
    mutate(Analysis = "Interval-censored (sensitivity)")
) %>%
  mutate(Value = fmt_ci(Estimate, Lower_95, Upper_95, 4)) %>%
  dplyr::select(Analysis, Cohort, Horizon_years, Metric, Value) %>%
  pivot_wider(names_from = Metric, values_from = Value)
write_csv(pairs, file.path(DIRS$summary, "Table3_paired_Ensemble_minus_SimpleCox.csv"))

recal <- mid %>%
  filter(Metric %in% c("Brier_t0", "CIL_t0", "Calibration_slope_t0", "OE_ratio", "Mean_predicted_risk", "Observed_risk_KM")) %>%
  mutate(Value = fmt_ci(Estimate, Lower_95, Upper_95, 4), Model = MODEL_LABELS[Model]) %>%
  dplyr::select(Cohort, Horizon_years, Model, Method, Metric, Value) %>%
  pivot_wider(names_from = Metric, values_from = Value)
write_csv(recal, file.path(DIRS$summary, "TableS_recalibration_midpoint.csv"))

# 内部验证汇总
iv <- list()
p1 <- file.path(DIRS$internal, "SimpleCox_bootstrap", "internal_bootstrap_optimism_corrected.csv")
if (file.exists(p1)) iv$sb <- read_csv(p1, show_col_types = FALSE) %>%
  transmute(Model = "Simple Cox", Method = "bootstrap optimism-corrected", Metric,
            Value = fmt_ci(Optimism_corrected, Lower_95, Upper_95, 4))
for (m in c("Ensemble", "SimpleCox")) {
  p <- file.path(DIRS$internal, paste0(m, "_split"), "internal_split_summary.csv")
  if (file.exists(p)) iv[[m]] <- read_csv(p, show_col_types = FALSE) %>%
      transmute(Model = MODEL_LABELS[[m]], Method = "repeated 70/30 split: mean (2.5th, 97.5th pct)", Metric,
                Value = fmt_ci(Mean, Q025, Q975, 4))
}
pb <- file.path(DIRS$internal, "Ensemble_bootstrap", "internal_bootstrap_optimism_corrected.csv")
if (file.exists(pb)) iv$eb <- read_csv(pb, show_col_types = FALSE) %>%
  transmute(Model = "Ensemble", Method = "bootstrap optimism-corrected", Metric,
            Value = fmt_ci(Optimism_corrected, Lower_95, Upper_95, 4))
if (length(iv)) write_csv(bind_rows(iv) %>% filter(Metric %in% c(key_metrics, "IBS_0_t0", "Global_calibration_slope")),
                          file.path(DIRS$summary, "Table_internal_validation_UKB.csv"))

# 森林图：C-index 与 AUC，按队列 × 模型 × 分析
fp <- bind_rows(mid, int) %>%
  filter(Method == "A_Frozen", Metric %in% c("C_index", "AUC_t0")) %>%
  mutate(Model = MODEL_LABELS[Model],
         Cohort = factor(Cohort, levels = rev(EXTERNAL_COHORTS)),
         Metric = recode(Metric, C_index = "C-index", AUC_t0 = "Time-dependent AUC at horizon"))
p <- ggplot(fp, aes(Estimate, Cohort, colour = Model, shape = Analysis)) +
  geom_vline(xintercept = 0.5, colour = "grey75", linetype = 2) +
  geom_errorbar(aes(xmin = Lower_95, xmax = Upper_95), width = .25, orientation = "y",
                position = position_dodge(width = .7)) +
  geom_point(size = 2.2, position = position_dodge(width = .7)) +
  facet_wrap(~Metric) +
  scale_colour_manual(values = c("Ensemble" = "#D1007F", "Simple Cox" = "#2166AC")) +
  labs(x = "Estimate (95% bootstrap CI)", y = NULL, colour = NULL, shape = NULL) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", legend.box = "vertical")
ggsave(file.path(DIRS$summary, "Figure_forest_discrimination.png"), p, width = 10, height = 6.5, dpi = 300)
ggsave(file.path(DIRS$summary, "Figure_forest_discrimination.pdf"), p, width = 10, height = 6.5)

print(wide, n = Inf, width = Inf)
message("汇总完成：", DIRS$summary)
