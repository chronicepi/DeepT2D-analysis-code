# 中国队列：以固定 DeepT2D 为参照的配对比较（41 中中国队列的参照为中国版本）
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) { f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); root <- normalizePath(file.path(dirname(f), "..")) }
suppressMessages(source(file.path(root, "R", "load_all.R"), encoding = "UTF-8"))
OUT <- file.path(OUTPUT_ROOT, "41_revision"); REFERENCE_METHOD <- "DeepT2D|UK"
r <- list()
for (nm in c("DFTJ_2013", "CHNS_2009", "CHARLS_2011")) {
  p <- read_csv(file.path(OUT, nm, "predictions.csv"), show_col_types = FALSE, col_types = cols(id = col_character())) %>%
    filter(Strategy %in% c("UK", "published", "glycaemic", "cox9"))
  ids <- unique(p$id); p$row <- match(p$id, ids)
  r[[nm]] <- evaluate_comparison(list(preds = p, t0 = 5), nm, env_int("T2D9_N_BOOT", 20L))
}
x <- bind_rows(r) %>% filter(Metric == "Diff_vs_reference_C_index", Method != "DeepT2D")
write_csv(bind_rows(r), file.path(OUT, "china_cohorts_frozen_vs_published.csv"))
print(x %>% mutate(v = sprintf("%.3f (%.3f to %.3f)", Estimate, Lower_95, Upper_95)) %>% select(Cohort, Method, v) %>%
        tidyr::pivot_wider(names_from = Cohort, values_from = v), width = Inf)
