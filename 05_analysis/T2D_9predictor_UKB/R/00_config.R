options(stringsAsFactors = FALSE)

env_chr <- function(name, default) {
  v <- Sys.getenv(name, unset = "")
  if (nzchar(v)) v else default
}
env_int <- function(name, default) {
  v <- suppressWarnings(as.integer(Sys.getenv(name, unset = "")))
  if (length(v) == 1L && is.finite(v)) v else as.integer(default)
}
env_flag <- function(name, default = FALSE) {
  v <- tolower(Sys.getenv(name, unset = ""))
  if (!nzchar(v)) return(isTRUE(default))
  v %in% c("1", "true", "yes", "y")
}

find_code_root <- function() {
  from_env <- Sys.getenv("T2D9_CODE_ROOT", unset = "")
  if (nzchar(from_env)) return(normalizePath(from_env, winslash = "/"))
  frame_files <- vapply(sys.frames(), function(fr) {
    if (is.null(fr$ofile)) "" else as.character(fr$ofile[1])
  }, character(1))
  cmd <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  cand <- unique(c(dirname(frame_files[nzchar(frame_files)]), dirname(cmd), getwd()))
  cand <- unique(c(cand, dirname(cand), dirname(dirname(cand))))
  hit <- cand[file.exists(file.path(cand, "R", "00_config.R"))]
  if (!length(hit)) stop("找不到 T2D_9predictor_UKB 代码目录；请设置 T2D9_CODE_ROOT", call. = FALSE)
  normalizePath(hit[1], winslash = "/")
}

CODE_ROOT <- find_code_root()
PROJECT_ROOT <- normalizePath(env_chr("T2D9_PROJECT_ROOT", dirname(CODE_ROOT)), winslash = "/")

# ------------------------------ 输入路径 ------------------------------------
DFTJ_CODE_DATA <- file.path(PROJECT_ROOT, "DFTJ_Derived", "Diabetes_Prediction_code_data")
PATHS <- list(
  ukb_dir = env_chr(
    "T2D9_UKB_DIR",
    file.path(DFTJ_CODE_DATA, "Comparative_models_data", "CDRS", "UKB", "data")
  ),
  dftj2013_dir = env_chr("T2D9_DFTJ2013_DIR", file.path(DFTJ_CODE_DATA, "DFTJ2013")),
  charls2015_dir = env_chr("T2D9_CHARLS2015_DIR", file.path(DFTJ_CODE_DATA, "CHARLS2015")),
  package_dir = env_chr(
    "T2D9_PACKAGE_DIR",
    file.path(PROJECT_ROOT, "incident_diabetes_9predictors_extended_20260924", "cohorts")
  )
)

# ------------------------------ 输出路径 ------------------------------------
QUICK_TEST <- env_flag("T2D9_QUICK_TEST", FALSE)
OUTPUT_ROOT <- Sys.getenv("T2D9_OUTPUT_DIR", unset = "")
if (!nzchar(OUTPUT_ROOT)) stop("Set T2D9_OUTPUT_DIR to an external results directory", call.=FALSE)
out_raw <- gsub("\\\\", "/", path.expand(OUTPUT_ROOT))
if (!grepl("^(/|[A-Za-z]:/)",out_raw)) out_raw <- file.path(getwd(),out_raw)
OUTPUT_ROOT <- normalizePath(out_raw, winslash="/", mustWork=FALSE)
repo_root <- normalizePath(file.path(CODE_ROOT,"../.."), winslash="/", mustWork=TRUE)
out_key <- tolower(gsub("\\\\", "/", OUTPUT_ROOT))
repo_key <- tolower(repo_root)
if (out_key == repo_key || startsWith(out_key,paste0(repo_key,"/")))
  stop("Results must be outside the code repository", call.=FALSE)
DIRS <- list(
  cohorts = file.path(OUTPUT_ROOT, "00_cohorts"),
  development = file.path(OUTPUT_ROOT, "01_UKB_development"),
  internal = file.path(OUTPUT_ROOT, "02_UKB_internal_validation"),
  external_mid = file.path(OUTPUT_ROOT, "03_external_midpoint_primary"),
  external_int = file.path(OUTPUT_ROOT, "04_external_interval_sensitivity"),
  summary = file.path(OUTPUT_ROOT, "05_summary")
)

# ------------------------------ 研究设计 ------------------------------------
# 9个预测变量 = 年龄、性别 + 7个标志物（不含尿酸、肌酐）
MARKERS <- c(
  "glycated_haemoglobin", "glucose", "hdl_cholesterol",
  "triglycerides", "wbc", "BMI", "waist"
)
UNITS <- c(
  glycated_haemoglobin = "percent (NGSP)", glucose = "mmol/L",
  hdl_cholesterol = "mmol/L", triglycerides = "mmol/L",
  wbc = "10^9/L", BMI = "kg/m^2", waist = "cm"
)
PREDICTORS <- c("age", "sex_numeric", MARKERS)

INTERACTIONS <- list(
  c("glycated_haemoglobin", "BMI"),
  c("hdl_cholesterol", "triglycerides")
)
RCS_VARIABLES <- c("glycated_haemoglobin", "glucose", "BMI")
RCS_KNOTS <- 3L

HORIZON_YEARS <- as.numeric(env_chr("T2D9_HORIZON", "5"))   # 敏感性分析可改为 3
# 外部队列随访不足5年时，自动下调评估时点（每次0.5年），要求时点后仍在随访
# 的人数（≥100 且 ≥队列10%）和时点前事件数都达到阈值；下调会写入输出表。
# 例：HRS 2016 最长随访约4.9年，4.5年时仅141人仍在随访，评估时点取4年。
MIN_AT_RISK_AT_HORIZON <- 100L
MIN_AT_RISK_FRACTION <- 0.10
MIN_EVENTS_BY_HORIZON <- 20L

# UKB：first occurrence 结局随访截止日。死亡登记最晚 2022-12，HES 英格兰
# 住院数据截止约 2022-10-31；5年风险不受影响（UKB
# 基线 2006–2010），但会影响全随访 Cox 拟合，因此改为较保守的日期。
UKB_STUDY_END <- as.Date(env_chr("T2D9_UKB_STUDY_END", "2022-10-31"))
DFTJ_STUDY_END <- as.Date("2018-12-31")
CHARLS2015_STUDY_END <- as.Date("2020-12-31")

# 外部队列主分析排除基线 HbA1c ≥ 6.5%（与 UKB、DFTJ 的基线定义一致）；
# 设为 FALSE 则保留，作为敏感性分析。
EXCLUDE_BASELINE_HBA1C_GE_6_5 <- !env_flag("T2D9_KEEP_BASELINE_HBA1C_GE_6_5", FALSE)

# ------------------------------ 计算量 --------------------------------------
SEED <- 2026L
WORKERS <- env_int("T2D9_WORKERS", max(1L, min(8L, parallel::detectCores() - 2L)))

if (QUICK_TEST) {
  UKB_SUBSAMPLE_N <- env_int("T2D9_UKB_SUBSAMPLE_N", 30000L)
  WINSOR_GRID <- c(0, 0.02)
  ALPHA_GRID <- c(0, 0.5, 1)
  N_FOLDS <- 3L
  N_CV_REPEATS <- 1L
  NLAMBDA <- 8L
  N_ENSEMBLE_INTERNAL <- 2L
  N_SIMPLE_INTERNAL_BOOT <- 5L
  N_EXTERNAL_BOOT <- 20L
  N_INTERVAL_BOOT <- 10L
} else {
  UKB_SUBSAMPLE_N <- env_int("T2D9_UKB_SUBSAMPLE_N", 0L)  # 0 = 全部
  WINSOR_GRID <- seq(0, 0.05, 0.01)
  ALPHA_GRID <- c(0, 0.5, 1)
  N_FOLDS <- 5L
  N_CV_REPEATS <- env_int("T2D9_N_CV_REPEATS", 5L)
  NLAMBDA <- 20L
  # UKB 约40万人：Ensemble 每次完整重拟合（含调参和逐步回归）约需半小时以上，
  # 默认用10次分层70/30重复划分做内部验证；可改为完整重拟合 bootstrap。
  N_ENSEMBLE_INTERNAL <- env_int("T2D9_N_ENSEMBLE_INTERNAL", 10L)
  N_SIMPLE_INTERNAL_BOOT <- env_int("T2D9_N_SIMPLE_INTERNAL_BOOT", 200L)
  N_EXTERNAL_BOOT <- env_int("T2D9_N_EXTERNAL_BOOT", 2000L)
  N_INTERVAL_BOOT <- env_int("T2D9_N_INTERVAL_BOOT", 1000L)
}
ENSEMBLE_INTERNAL_METHOD <- env_chr("T2D9_ENSEMBLE_INTERNAL_METHOD", "split")  # split | bootstrap

# CHARLS_2015 与 CHARLS_2011 人群重叠；加载函数保留
EXTERNAL_COHORTS <- c("DFTJ_2013", "CHNS_2009", "CHARLS_2011", "HRS_2016", "ELSA_2008")
COHORT_ROLE <- c(
  DFTJ_2013 = "primary", CHNS_2009 = "primary", CHARLS_2011 = "primary",
  HRS_2016 = "primary", ELSA_2008 = "primary",
  CHARLS_2015 = "supplementary (overlaps CHARLS 2011 participants)"
)

dir_create_all <- function() {
  for (d in DIRS) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  invisible(TRUE)
}
