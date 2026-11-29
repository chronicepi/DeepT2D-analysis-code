# Analysis dependencies

## Prerequisites outside this repository

The numerical revision runner consumes a prepared baseline containing 00_cohorts/, 01_UKB_development/, 06_model_zoo/ and 32_DeepT2D/. In particular it needs ukb_dev_data.csv, England model scores for UKB and all five external cohorts, the SimpleCox bundle and deepsurv_england configuration/preprocessing/weights. Additional UKB covariates in 32_DeepT2D/ukb_qdiabetes_extra_vars.rds must be present. Raw/harmonised comparator covariates are read from the external data root.

Optional baseline directories copied when present are 11_competing_risk/, 12_comparators/, 33_internal_validation/ and model_benchmark/. Existing scotland_wales_*.csv ascertainment summaries are also copied. 

To rebuild those prerequisites, the retained scripts include 01_build_cohorts.R, 02_develop_UKB_models.R, 32_ukb_internal_splits.R, 36_ukb_qdiabetes_extra_vars.R, predictor export functions in R/05_model_zoo.R, and neural training/scoring in benchmark/. Script 36 requires T2D9_UKB_STRUCTURED_DIR. Rebuilding harmonised survey inputs is not fully automated. Retraining remains an explicit upstream task, not an implicit action of the revision runner.

Top-level england_model/ weights are retained unchanged. Existing scoring expects matching configuration and weights under <results>/06_model_zoo/deepsurv_england/. Weights alone do not supply the required predictor CSVs, scores or data.
