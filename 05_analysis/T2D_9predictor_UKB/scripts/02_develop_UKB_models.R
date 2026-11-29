# 第2步：在完整 UKB 开发队列上调参并拟合最终 Ensemble 与 Simple Cox，冻结保存
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")

ukb <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))
df <- ukb$data
message(sprintf("UKB 开发队列：n=%d，事件=%d，%g年内事件=%d",
                nrow(df), sum(df$diabetes_event), HORIZON_YEARS,
                sum(df$diabetes_event == 1 & df$diabetes_survival_time <= HORIZON_YEARS)))

message("== Simple Cox")
simple <- fit_simple_cox_bundle(df, "UKB")
saveRDS(simple, file.path(DIRS$development, "simplecox_bundle_UKB_9predictor.rds"))
sd_by_var <- vapply(PREDICTORS, function(v) sd(df[[v]]), numeric(1))
ct <- simple$diagnostics$coef_table
hr <- data.frame(
  Predictor = rownames(ct), Unit = c("years", "1=men", UNITS[MARKERS]),
  beta = ct[, "coef"], SE = ct[, "se(coef)"],
  HR_per_unit = exp(ct[, "coef"]),
  HR_per_unit_L95 = exp(ct[, "coef"] - 1.96 * ct[, "se(coef)"]),
  HR_per_unit_U95 = exp(ct[, "coef"] + 1.96 * ct[, "se(coef)"]),
  SD = sd_by_var[rownames(ct)],
  HR_per_SD = exp(ct[, "coef"] * sd_by_var[rownames(ct)]),
  P = ct[, "Pr(>|z|)"]
)
write_csv(hr, file.path(DIRS$development, "SimpleCox_hazard_ratios.csv"))

message("== Ensemble：全开发队列调参（耗时较长）")
t_start <- Sys.time()
tuning <- tune_model_grid(df, seed = SEED + 7919L, workers = WORKERS)
write_csv(tuning$grid, file.path(DIRS$development, "Ensemble_tuning_grid.csv"))
ens <- fit_ensemble_bundle(df, tuning, "UKB")
saveRDS(ens, file.path(DIRS$development, "ensemble_bundle_UKB_9predictor.rds"))
message("Ensemble 完成，用时 ", format(Sys.time() - t_start))

sel <- tuning$selected
write_csv(data.frame(
  Item = c(names(sel), "final_features", "step_selected", paste0("nonzero_", names(ens$diagnostics$glmnet_nonzero))),
  Value = c(vapply(sel, as.character, character(1)), paste(ens$final_features, collapse = "; "),
            paste(ens$diagnostics$step_selected, collapse = "; "), as.character(ens$diagnostics$glmnet_nonzero))
), file.path(DIRS$development, "Ensemble_selected_hyperparameters.csv"))

apparent <- bind_rows(
  mutate(evaluate_bundle(ens, df, HORIZON_YEARS, "Apparent"), Model = "Ensemble", .before = 1),
  mutate(evaluate_bundle(simple, df, HORIZON_YEARS, "Apparent"), Model = "SimpleCox", .before = 1)
)
write_csv(apparent, file.path(DIRS$development, "apparent_performance_UKB.csv"))
print(apparent)
