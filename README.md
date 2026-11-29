# DeepT2D analysis code

This repository contains the code for developing and validating DeepT2D, comparing it with published diabetes risk scores, updating the model in local populations, and generating study figures. It includes the trained England model and configuration. Individual-level cohort data and prepared analysis inputs are not included.

## Repository structure

| Path | Contents |
| --- | --- |
| `05_analysis/run_analysis.py` | Entry point for the analysis pipeline |
| `05_analysis/T2D_9predictor_UKB/scripts/` | Cohort preparation, model development, validation, local updating, and sensitivity analysis scripts |
| `05_analysis/T2D_9predictor_UKB/R/` | R functions used by the analysis scripts |
| `05_analysis/T2D_9predictor_UKB/benchmark/` | Model training, scoring, and interpretation code |
| `05_analysis/analysis_updates/` | Figure-generation scripts and supporting calculations |
| `england_model/` | Trained England model weights for five seeds and model configuration |
| `environment/` | Recorded R and Python package versions |
| `PIPELINE.md` | Details of the prepared inputs and upstream dependencies |

## Software requirements

The analysis uses R and Python. `Rscript` must be available. Package versions are recorded in `environment/`.

Install the Python packages used for figure generation with:

```text
python -m pip install -r 05_analysis/analysis_updates/requirements.txt
```

Use `--rscript`, `--python`, and `--figure-python` to specify executable paths when needed. The corresponding environment variables are `T2D9_RSCRIPT`, `T2D9_PYTHON`, and `T2D9_FIGURE_PYTHON`.

The interval sensitivity analysis uses R by default. The optional `--interval-fast` implementation requires Rcpp and a working C++ compiler. Figure generation uses Arial fonts.

## Required inputs

The analysis pipeline requires an external data directory and a prepared baseline directory containing:

```text
00_cohorts/
01_UKB_development/
06_model_zoo/
32_DeepT2D/
```

These inputs include cohort objects, predictor data, England model scores, the comparison Cox model, and additional UK Biobank comparator variables. Model scoring requires matching configuration, preprocessing information, and weights under `06_model_zoo/deepsurv_england/` in the prepared results. The weights in `england_model/` alone are not sufficient to run the analysis.

See [PIPELINE.md](PIPELINE.md) for further input requirements. The repository includes upstream preparation and training scripts, but preparation of the harmonised survey inputs is not fully automated. The analysis command below uses prepared inputs and does not automatically retrain the England model.

## Run the analysis

Run all commands from the repository root. The following example assumes that the input data and prepared baseline are stored outside the code repository:

```text
python 05_analysis/run_analysis.py revision --baseline ../study_results/prepared_baseline --data-root ../study_data --output ../study_results/analysis_results --bootstrap 1000 --workers 1 --skip-figures
```

The `revision` argument selects the analysis mode implemented by the runner. This example runs the numerical analyses and leaves figure generation to the separate command below.

Use a new output directory outside the code repository. The baseline and output directories must be separate and non-nested. Analysis outputs and execution logs are written to the specified output directory.

Add `--dry-run` to preview the analysis steps without executing them or copying inputs. To view all options, run:

```text
python 05_analysis/run_analysis.py --help
```

## Generate figures

Generate the main figures from completed analysis results:

```text
python 05_analysis/analysis_updates/run_figures.py --results ../study_results/analysis_results --output ../study_results/figure_export
```

Add `--supplementary` to include supplementary figures, or `--only 1 2` to select individual main figures. Figure generation requires the saved predictions and cohort objects used by the supporting calculations. These calculations include cumulative gains and, for supplementary rendering, matched-screening bootstrap analyses unless existing aggregates are supplied. Figures are exported as PNG, PDF, and TIFF files.

The five main figures show:

1. Discrimination and pooled differences between models.
2. Ten-year and subgroup discrimination.
3. Local updating learning curves.
4. Cumulative capture of future diabetes cases.
5. Decision curves after local updating.

## Comparator implementation

The seven published comparators are QDiabetes-2018 Model A, QDiabetes-2018 Model C, TOPICS 6, ARIC, Framingham Offspring, Cambridge, and the New Chinese Diabetes Risk Score (NCDRS).

Published coefficients are used with the variable substitutions and reference categories implemented in the code. Each comparator score is mapped to absolute risk using an England-fitted model. The resulting probabilities therefore reflect this study's risk mapping, rather than the original published absolute-risk equations.

TOPICS 6 uses the categorical NLA+FPG+HbA1c model in table 3 of Heianza et al. (Diabetologia 2012; DOI: 10.1007/s00125-012-2712-0). The primary implementation uses the published logistic coefficients; the integer score is evaluated separately as a sensitivity analysis. Glucose is expressed in mmol/L and HbA1c in NGSP percent.

The main prediction horizon is five years, except in HRS, where it is four years. Harrell's C statistic uses all available follow-up. Ten-year prediction is evaluated in UKB-SW and ELSA.
