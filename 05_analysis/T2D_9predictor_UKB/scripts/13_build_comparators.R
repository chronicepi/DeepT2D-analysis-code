# Step 13: prepare common complete-case samples; do not refit comparator coefficients.
# 构建各外部队列的“共同完整病例样本”（所有方法在同一批人上比较）。
root <- Sys.getenv("T2D9_CODE_ROOT")
if (!nzchar(root)) {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  root <- normalizePath(file.path(dirname(f), ".."))
}
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
OUT <- file.path(OUTPUT_ROOT, "12_comparators")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)


audit <- list(); variants <- list(); common <- list()
for (nm in EXTERNAL_COHORTS) {
  co <- readRDS(file.path(DIRS$cohorts, paste0(nm, ".rds")))
  avail <- COHORT_AVAIL[[nm]]
  d <- prepare_comparator_data(co$data, load_comparator_covariates(nm), avail)
  need <- intersect(avail, names(d))
  cc <- d %>% filter(if_all(all_of(need), ~ !is.na(.x)))
  miss <- vapply(need, function(v) sum(is.na(d[[v]])), numeric(1))
  audit[[nm]] <- data.frame(Cohort = nm, N_full = nrow(d), Events_full = sum(d$diabetes_event),
                            N_common = nrow(cc), Events_common = sum(cc$diabetes_event),
                            Variables_available = paste(avail, collapse = ";"),
                            Missing_by_variable = paste(sprintf("%s=%d", names(miss), miss), collapse = ";"))
  common[[nm]] <- list(data = cc, audit = co$audit, name = nm)
  saveRDS(common[[nm]], file.path(OUT, paste0(nm, "_common.rds")))
  message(sprintf("[%s] 共同样本 %d/%d 人，事件 %d/%d", nm, nrow(cc), nrow(d), sum(cc$diabetes_event), sum(d$diabetes_event)))
}
write_csv(bind_rows(audit), file.path(OUT, "common_sample_audit.csv"))


message("Common samples prepared. Run 35_build_deept2d_bundle.R to build all seven published-coefficient bundles.")
