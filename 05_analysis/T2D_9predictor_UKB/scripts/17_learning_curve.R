# 第17步：学习曲线——本地更新最少需要多少事件（各外部队列共同样本）
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
library(ggplot2)
CMP <- file.path(OUTPUT_ROOT, "12_comparators")
OUT <- file.path(OUTPUT_ROOT, "16_learning_curve")
deepsurv <- readRDS(file.path(ZOO_DIR, "bundle_DeepT2D.rds"))
comparators <- setNames(lapply(COMPARATORS, function(s) readRDS(file.path(CMP, paste0("bundle_", s, ".rds")))), COMPARATORS)
todo <- Sys.getenv("T2D9_COHORTS", unset = "")
todo <- if (nzchar(todo)) strsplit(todo, ",")[[1]] else EXTERNAL_COHORTS
res <- list()
for (nm in todo) {
  co <- readRDS(file.path(CMP, paste0(nm, "_common.rds")))
  message("== 学习曲线：", nm)
  inputs <- build_method_inputs(co, deepsurv, comparators)
  assert_published_comparators(comparators)
  res[[nm]] <- learning_curve_cohort(co, inputs, file.path(OUT, nm),
                                     n_outer = env_int("T2D9_LC_OUTER", 5L), n_inner = env_int("T2D9_LC_INNER", 20L))
}
write_published_policy(OUT)
fs <- file.path(OUT, EXTERNAL_COHORTS, "learning_curve_summary.csv")
summ <- bind_rows(lapply(fs[file.exists(fs)], read_csv, show_col_types = FALSE))
thr <- bind_rows(lapply(sub("summary", "thresholds", fs[file.exists(fs)]), read_csv, show_col_types = FALSE))
write_csv(summ, file.path(OUT, "ALL_learning_curve_summary.csv"))
write_csv(thr, file.path(OUT, "ALL_learning_curve_thresholds.csv"))

show <- c("DeepT2D|S7", "DeepT2D|Adaptive", "DeepT2D|S2", paste0(COMPARATORS, "|S2"), "Local-only 9-var Cox")
pd <- summ %>% filter(!Full_pool, Strategy %in% show) %>% mutate(Strategy = factor(Strategy, levels = show))
ref <- summ %>% filter(Strategy == "DeepT2D|S0") %>% group_by(Cohort) %>% summarise(C = first(C_frozen_DeepT2D))
p1 <- ggplot(pd, aes(Events, C_median, colour = Strategy, fill = Strategy)) +
  geom_ribbon(aes(ymin = C_q10, ymax = C_q90), alpha = .12, colour = NA) + geom_line() + geom_point(size = 1) +
  geom_hline(data = ref, aes(yintercept = C), linetype = 2, colour = "grey40") +
  scale_x_log10() + facet_wrap(~Cohort, scales = "free_y") +
  labs(x = "Local events used for updating (log scale)", y = "C-index in held-out local test set (median, 10th–90th pct)",
       colour = NULL, fill = NULL, caption = "Dashed line: frozen DeepT2D (no local data)") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(OUT, "Figure_learning_curve_C_index.png"), p1, width = 11, height = 7.5, dpi = 300)
p2 <- ggplot(pd, aes(Events, Prop_calibration_usable, colour = Strategy)) +
  geom_hline(yintercept = LC_PASS_PROP, linetype = 2, colour = "grey40") + geom_line() + geom_point(size = 1) +
  scale_x_log10() + facet_wrap(~Cohort) + scale_y_continuous(labels = scales::percent) +
  labs(x = "Local events used for updating (log scale)",
       y = "Replicates with O/E 0.8–1.25 and calibration slope 0.8–1.2", colour = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(OUT, "Figure_learning_curve_calibration.png"), p2, width = 11, height = 7.5, dpi = 300)
options(width = 200); print(thr %>% filter(Strategy %in% show), n = Inf, width = Inf)
