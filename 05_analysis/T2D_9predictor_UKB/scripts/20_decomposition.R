# 第20步：分解分析——本框架相对经典评分的优势来自哪里？
#   逐步对比（同一交叉拟合预测，配对 bootstrap，再跨队列随机效应合并）：
#     步骤1 模型：参照经典评分 S2 → DeepT2D S2
#     步骤2 迁移策略：DeepT2D S2 → DeepT2D 3R（代码名 S7）
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(metafor))
IN <- file.path(OUTPUT_ROOT, "13_main_comparison")
OUT <- file.path(OUTPUT_ROOT, "19_decomposition")
dir.create(OUT, showWarnings = FALSE)
N_BOOT <- env_int("T2D9_N_DECOMP_BOOT", 1000L)
REF <- Sys.getenv("T2D9_DECOMP_REF", "QDiabetesC")   # 参照经典评分（合并 C-index 最高者；结果出来后确定）
steps <- setNames(list(c(paste0(REF, "|S2"), "DeepT2D|S2"), c("DeepT2D|S2", "DeepT2D|S7"), c(paste0(REF, "|S2"), "DeepT2D|S7")),
                  c(sprintf("1 Model (%s -> DeepT2D, both recalibrated)", REF), "2 Transfer strategy (recalibration -> 3R)",
                    sprintf("Total (%s recalibrated -> DeepT2D + 3R)", REF)))
rows <- list()
for (nm in EXTERNAL_COHORTS) {
  assert_published_prediction_policy(file.path(IN,nm))
  p <- read_csv(file.path(IN, nm, "crossfitted_predictions.csv"), show_col_types = FALSE, col_types = cols(id = col_character())) %>%
    mutate(Key = paste(Method, Strategy, sep = "|"))
  ids <- sort(unique(p$id))
  keys <- unique(unlist(steps))
  R <- sapply(keys, function(k) { z <- p[p$Key == k, ]; z$risk[match(ids, z$id)] })
  b0 <- p[p$Key == keys[1], ]; b0 <- b0[match(ids, b0$id), ]
  time <- b0$time; event <- b0$event
  cidx <- function(idx, k) calc_cindex(time[idx], event[idx], qlogis(pmin(pmax(R[idx, k], 1e-8), 1 - 1e-8)))
  one <- function(idx) vapply(steps, function(s) cidx(idx, s[2]) - cidx(idx, s[1]), numeric(1))
  pt <- one(seq_along(time))
  bs <- simplify2array(par_lapply(seq_len(N_BOOT), function(b) { set.seed(SEED + b); one(sample.int(length(time), replace = TRUE)) }))
  for (s in names(steps)) rows[[length(rows) + 1]] <- data.frame(Cohort = nm, Step = s, Delta_C = pt[[s]], SE = sd(bs[s, ]),
    Lower_95 = quantile(bs[s, ], .025), Upper_95 = quantile(bs[s, ], .975))
  message("== 分解完成：", nm)
}
per <- bind_rows(rows)
pooled <- per %>% group_by(Step) %>% group_modify(~ {
  f <- rma(yi = .x$Delta_C, sei = .x$SE, method = "REML"); pr <- predict(f)
  tibble(Pooled_Delta_C = pr$pred, CI_low = pr$ci.lb, CI_high = pr$ci.ub, PI_low = pr$pi.lb, PI_high = pr$pi.ub, I2 = f$I2)
}) %>% ungroup()
write_csv(per, file.path(OUT, "decomposition_by_cohort.csv"))
write_csv(pooled, file.path(OUT, "decomposition_pooled.csv"))
options(width = 200); print(pooled); print(per %>% mutate(v = sprintf("%+.3f (%+.3f, %+.3f)", Delta_C, Lower_95, Upper_95)) %>%
  select(Cohort, Step, v) %>% tidyr::pivot_wider(names_from = Step, values_from = v), width = Inf)

write_published_policy(OUT)

source(file.path(root, 'scripts/20b_reuse_primary_total_contrast.R'), encoding='UTF-8')
