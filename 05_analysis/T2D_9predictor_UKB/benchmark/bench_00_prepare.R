cmd <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- normalizePath(file.path(dirname(cmd), ".."))
Sys.setenv(T2D9_CODE_ROOT = root)
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")

BENCH_DIR <- file.path(OUTPUT_ROOT, "model_benchmark")
dir.create(file.path(BENCH_DIR, "scores"), recursive = TRUE, showWarnings = FALSE)

ukb <- readRDS(file.path(DIRS$cohorts, "UKB.rds"))$data
sp1 <- make_stratified_split(ukb$diabetes_event, 0.70, SEED)          # 开发 70% / 测试 30%
dev_idx <- sp1$train
sp2 <- make_stratified_split(ukb$diabetes_event[dev_idx], 0.70, SEED + 1L)  # 开发内 A 70% / B 30%
split <- rep("T", nrow(ukb))
split[dev_idx[sp2$train]] <- "A"
split[dev_idx[sp2$test]] <- "B"

out <- data.frame(id = ukb$id, split = split, ukb[, PREDICTORS],
                  time = ukb$diabetes_survival_time, event = ukb$diabetes_event)
write_csv(out, file.path(BENCH_DIR, "ukb_benchmark_data.csv"))
print(out %>% group_by(split) %>% summarise(n = n(), events = sum(event),
                                            events_5y = sum(event == 1 & time <= 5)))
