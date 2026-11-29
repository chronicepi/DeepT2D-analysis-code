# 第19步（敏感性 J1）：主要比较改用区间删失评估（Turnbull NPMLE；确定顺序配对 C-index）
#   直接使用第14步保存的交叉拟合预测（模型与更新不变，只改变结局时间的处理方式）
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
if (env_flag("T2D9_INTERVAL_FAST", FALSE)) {
  cache <- file.path(OUTPUT_ROOT,"interval_cpp_cache")
  dir.create(cache, recursive=TRUE, showWarnings=FALSE)
  Rcpp::sourceCpp(file.path(root,"R/interval_concordance.cpp"),cacheDir=cache)
  cindex_interval <- interval_concordance
}

IN <- file.path(OUTPUT_ROOT, "13_main_comparison")
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
OUT <- file.path(OUTPUT_ROOT, "18_sensitivity_J1_interval")
dir.create(OUT, showWarnings = FALSE)
N_BOOT <- env_int("T2D9_N_INTERVAL_BOOT", 500L)
KEYS <- c("DeepT2D|S7", "DeepT2D|S0", "DeepT2D|S2", paste0(COMPARATORS, "|S2"))
rows <- list()
for (nm in EXTERNAL_COHORTS) {
  assert_published_prediction_policy(file.path(IN,nm))
  p <- read_csv(file.path(IN, nm, "crossfitted_predictions.csv"), show_col_types = FALSE, col_types = cols(id = col_character())) %>%
    mutate(Key = paste(Method, Strategy, sep = "|")) %>% filter(Key %in% KEYS)
  co <- readRDS(file.path(CMP, paste0(nm, "_common.rds")))$data
  ids <- sort(unique(p$id))
  cd <- co[match(ids, co$id), ]
  L <- cd$interval_L; R <- cd$interval_R
  t0 <- choose_eval_horizon(cd$diabetes_survival_time, cd$diabetes_event)
  Rk <- sapply(KEYS, function(k) { z <- p[p$Key == k, ]; z$risk[match(ids, z$id)] })
  one <- function(idx) {
    fit <- turnbull_fit(L[idx], R[idx])
    m <- t(sapply(KEYS, function(k) {
      r <- Rk[idx, k]
      v <- interval_metric_row(L[idx], R[idx], qlogis(pmin(pmax(r, 1e-8), 1 - 1e-8)), r, t0, k, fit)
      unlist(v[, c("C_index", "AUC_t0", "Calibration_slope_t0", "OE_ratio", "Brier_t0")])
    }))
    list(m = m, d = sweep(m, 2, m["DeepT2D|S7", ], "-"))
  }
  pt <- one(seq_along(L))
  bs <- par_lapply(seq_len(N_BOOT), function(b) { set.seed(SEED + b); tryCatch(one(sample.int(length(L), replace = TRUE)), error = function(e) NULL) })
  bs <- bs[!vapply(bs, is.null, logical(1))]
  bm <- simplify2array(lapply(bs, `[[`, "m")); bd <- simplify2array(lapply(bs, `[[`, "d"))
  for (k in KEYS) for (v in colnames(pt$m)) rows[[length(rows) + 1]] <- data.frame(
    Cohort = nm, Horizon_years = t0, Key = k, Metric = v, Estimate = pt$m[k, v],
    Lower_95 = quantile(bm[k, v, ], .025, na.rm = TRUE), Upper_95 = quantile(bm[k, v, ], .975, na.rm = TRUE),
    Diff_vs_framework = pt$d[k, v], Diff_L95 = quantile(bd[k, v, ], .025, na.rm = TRUE), Diff_U95 = quantile(bd[k, v, ], .975, na.rm = TRUE))
  message("== 区间删失敏感性完成：", nm)
}
res <- bind_rows(rows)
write_csv(res, file.path(OUT, "interval_censored_main_comparison.csv"))
options(width = 200)
print(res %>% filter(Metric == "C_index") %>% mutate(v = sprintf("%.3f", Estimate)) %>% select(Cohort, Key, v) %>%
        tidyr::pivot_wider(names_from = Key, values_from = v), width = Inf)
