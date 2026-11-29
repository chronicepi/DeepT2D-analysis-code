# 载入全部函数与配置。各 scripts/*.R 开头 source 本文件。
local({
  here <- NULL
  for (fr in rev(sys.frames())) if (!is.null(fr$ofile)) { here <- dirname(fr$ofile); break }
  if (is.null(here)) {
    cmd <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    here <- if (length(cmd)) file.path(dirname(cmd), "..", "R") else file.path(getwd(), "R")
  }
  here <- normalizePath(here, winslash = "/")
  if (!nzchar(Sys.getenv("T2D9_CODE_ROOT"))) Sys.setenv(T2D9_CODE_ROOT = dirname(here))
  for (f in c("00_config.R", "01_model_core.R", "02_cohorts.R", "03_interval_metrics.R", "04_validation.R", "05_model_zoo.R", "06_transfer.R", "07_learning_curve.R", "08_comparators.R", "09_main_comparison.R")) {
    source(file.path(here, f), encoding = "UTF-8")
  }
})
dir_create_all()
