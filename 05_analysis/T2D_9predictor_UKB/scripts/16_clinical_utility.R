root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
library(ggplot2)
IN <- file.path(OUTPUT_ROOT, "13_main_comparison")
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
OUT <- file.path(OUTPUT_ROOT, "15_clinical_utility")
dir.create(OUT, showWarnings = FALSE)
N_BOOT <- env_int("T2D9_N_UTILITY_BOOT", 1000L)
KEYS <- c("DeepT2D|S7", "DeepT2D|S0", paste0(COMPARATORS, "|S2"))

# 在 t0 的 IPCW 加权“病例/非病例”；flag 为是否被标记
screen_stats <- function(z, flag) {
  n <- length(flag)
  tp <- sum(z$w * (z$y == 1L) * flag) / n; fp <- sum(z$w * (z$y == 0L) * flag) / n
  cases <- sum(z$w * (z$y == 1L)) / n
  c(Flagged_pct = 100 * mean(flag), Sensitivity = tp / cases, PPV = tp / (tp + fp),
    Cases_detected_per_1000 = 1000 * tp)
}

all_rows <- list(); dca_rows <- list(); match_rows <- list()
for (nm in EXTERNAL_COHORTS) {
  assert_published_prediction_policy(file.path(IN,nm))
  f <- file.path(IN, nm, "crossfitted_predictions.csv")
  if (!file.exists(f)) next
  p <- read_csv(f, show_col_types = FALSE, col_types = cols(id = col_character())) %>%
    mutate(Key = paste(Method, Strategy, sep = "|")) %>% filter(Key %in% KEYS)
  co <- readRDS(file.path(CMP, paste0(nm, "_common.rds")))$data
  base <- p %>% filter(Key == KEYS[1]) %>% arrange(id)
  time <- base$time; event <- base$event
  t0 <- choose_eval_horizon(time, event)
  R <- sapply(KEYS, function(k) { z <- p[p$Key == k, ]; z$risk[match(base$id, z$id)] })
  cd <- co[match(base$id, co$id), ]
  rules <- cbind(`Glucose>=5.6` = cd$glucose >= 5.6)
  z <- ipcw_binary_data(time, event, t0)

  # (1) 决策曲线
  thr <- seq(0.005, 0.20, by = 0.005)
  for (k in KEYS) dca_rows[[length(dca_rows) + 1]] <- data.frame(Cohort = nm, Model = k, Threshold = thr,
    Net_benefit = net_benefit_ipcw(time, event, R[, k], thr, t0))
  dca_rows[[length(dca_rows) + 1]] <- data.frame(Cohort = nm, Model = "Treat all", Threshold = thr,
    Net_benefit = net_benefit_ipcw(time, event, rep(1, length(time)), thr, t0))
  for (r in colnames(rules)) {
    fl <- rules[, r]; n <- length(fl)
    tp <- sum(z$w * (z$y == 1L) * fl) / n; fp <- sum(z$w * (z$y == 0L) * fl) / n
    dca_rows[[length(dca_rows) + 1]] <- data.frame(Cohort = nm, Model = r, Threshold = thr, Net_benefit = tp - fp * thr / (1 - thr))
  }

  # (2) 固定筛查比例 + 糖尿病前期标准
  for (k in KEYS) for (q in c(0.10, 0.20)) {
    fl <- R[, k] >= quantile(R[, k], 1 - q)
    all_rows[[length(all_rows) + 1]] <- data.frame(Cohort = nm, Horizon_years = t0, Rule = sprintf("%s top %d%%", k, 100 * q),
                                                   t(screen_stats(z, fl)))
  }
  for (r in colnames(rules)) all_rows[[length(all_rows) + 1]] <- data.frame(Cohort = nm, Horizon_years = t0, Rule = r,
                                                                             t(screen_stats(z, rules[, r])))

  # (3) 与糖尿病前期标准“标记同样多的人”时的比较（配对 bootstrap）
  one <- function(idx) {
    zz <- ipcw_binary_data(time[idx], event[idx], t0)
    sapply(colnames(rules), function(r) {
      fl_rule <- rules[idx, r]
      q <- mean(fl_rule)
      rk <- R[idx, "DeepT2D|S7"]
      fl_model <- rk >= quantile(rk, 1 - q)
      a <- screen_stats(zz, fl_model); b <- screen_stats(zz, fl_rule)
      c(Flagged_pct = 100 * q, Sens_model = a[["Sensitivity"]], Sens_rule = b[["Sensitivity"]],
        Extra_cases_per_1000 = a[["Cases_detected_per_1000"]] - b[["Cases_detected_per_1000"]],
        PPV_model = a[["PPV"]], PPV_rule = b[["PPV"]])
    })
  }
  pt <- one(seq_along(time))
  bs <- par_lapply(seq_len(N_BOOT), function(b) { set.seed(SEED + b); one(sample.int(length(time), replace = TRUE)) })
  bs <- simplify2array(bs)
  for (r in colnames(pt)) for (v in rownames(pt)) {
    x <- bs[v, r, ]
    match_rows[[length(match_rows) + 1]] <- data.frame(Cohort = nm, Horizon_years = t0, Rule = r, Metric = v, Estimate = pt[v, r],
      Lower_95 = quantile(x, .025, na.rm = TRUE), Upper_95 = quantile(x, .975, na.rm = TRUE))
  }
  message("== 临床效用完成：", nm)
}
screen <- bind_rows(all_rows); dca <- bind_rows(dca_rows); matched <- bind_rows(match_rows)
write_csv(screen, file.path(OUT, "screening_top10_20_and_prediabetes_rules.csv"))
write_csv(dca, file.path(OUT, "DCA_all_cohorts.csv"))
write_csv(matched, file.path(OUT, "framework_vs_prediabetes_rules_matched_flag_rate.csv"))

lab <- c("TOPICS6|S2"="TOPICS 6 recalibrated", "QDiabetesC|S2"="QDiabetes Model C recalibrated", "DeepT2D|S7" = "Our framework (DeepT2D + 3R)", "DeepT2D|S0" = "DeepT2D frozen",
         "QDiabetes|S2" = "QDiabetes recalibrated", "ARIC|S2" = "ARIC recalibrated",
         "CDRS|S2" = "Cambridge recalibrated", "FOS|S2" = "Framingham Offspring recalibrated")
dd <- dca %>% mutate(Model = ifelse(Model %in% names(lab), lab[Model], Model)) %>%
  filter(!Model %in% c("DeepT2D frozen"))
p <- ggplot(dd, aes(Threshold * 100, Net_benefit, colour = Model)) +
  geom_hline(yintercept = 0, colour = "grey70") + geom_line(linewidth = .6) +
  facet_wrap(~Cohort, scales = "free_y") +
  coord_cartesian(ylim = c(-0.005, NA)) +
  labs(x = "Risk threshold (%)", y = "Net benefit", colour = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom") + guides(colour = guide_legend(ncol = 3))
ggsave(file.path(OUT, "Figure_DCA_all_cohorts.png"), p, width = 11, height = 7.5, dpi = 300)
ggsave(file.path(OUT, "Figure_DCA_all_cohorts.pdf"), p, width = 11, height = 7.5)
options(width = 200)
print(matched %>% filter(Metric %in% c("Flagged_pct", "Sens_model", "Sens_rule", "Extra_cases_per_1000")) %>%
        mutate(v = sprintf("%.3f (%.3f-%.3f)", Estimate, Lower_95, Upper_95)) %>% select(Cohort, Rule, Metric, v) %>%
        tidyr::pivot_wider(names_from = Metric, values_from = v), n = Inf, width = Inf)

write_published_policy(OUT)
