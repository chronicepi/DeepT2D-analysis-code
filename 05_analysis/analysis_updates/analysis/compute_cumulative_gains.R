args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(3L,4L))
pkg <- normalizePath(args[1], winslash="/", mustWork=TRUE)
run <- normalizePath(args[2], winslash="/", mustWork=TRUE)
if (dir.exists(args[3]) || file.exists(args[3])) stop("Output already exists; choose a new directory")
dir.create(args[3], recursive=TRUE)
out <- normalizePath(args[3], winslash="/", mustWork=TRUE)
suppressPackageStartupMessages(library(survival))
core <- file.path(pkg, "05_analysis/T2D_9predictor_UKB/R/01_model_core.R")
needed <- c("fit_censor_km", "surv_at", "ipcw_binary_data")
loaded <- character()
for (expr in parse(core)) {
  if (is.call(expr) && as.character(expr[[1]])[1] == "<-" && is.symbol(expr[[2]]) &&
      as.character(expr[[2]]) %in% needed) {
    eval(expr); loaded <- c(loaded, as.character(expr[[2]]))
  }
}
stopifnot(setequal(loaded, needed))
cu <- read.csv(file.path(run, "41_revision/clinical_utility.csv"))
models <- c("DeepT2D", "ARIC", "QDiabetes", "FOS", "CDRS", "NCDRS", "QDiabetesC", "TOPICS6")
cohorts <- c("UKB_Scotland_Wales", "ELSA_2008", "HRS_2016", "DFTJ_2013", "CHNS_2009", "CHARLS_2011")
curves <- list(); audits <- list(); tenths <- list(); samples <- list()
for (cohort in cohorts) {
  p <- read.csv(file.path(run, "41_revision", cohort, "predictions.csv"), colClasses=c(id="character"))
  base <- p[p$Method == "DeepT2D" & p$Strategy == "UK", ]
  n <- nrow(base)
  stopifnot(n > 0, !anyDuplicated(base$id), all(is.finite(base$time)), all(base$event %in% c(0,1)))
  horizon <- unique(cu$Horizon_years[cu$Cohort == cohort])
  stopifnot(length(horizon) == 1, horizon == if (cohort == "HRS_2016") 4 else 5)
  z <- ipcw_binary_data(base$time, base$event, horizon)
  event_weight <- z$w * z$y
  event_total <- sum(event_weight)
  stopifnot(event_total > 0, all(is.finite(event_weight)))
  samples[[cohort]] <- data.frame(Cohort=cohort, N=n, Horizon_years=horizon,
    Observed_cases_by_horizon=sum(z$y), IPCW_cases_by_horizon=event_total)
  for (model in models) {
    strategy <- if (model == "DeepT2D") "UK" else "published"
    d <- p[p$Method == model & p$Strategy == strategy, ]
    stopifnot(nrow(d)==n, !anyDuplicated(d$id), setequal(d$id,base$id))
    d <- d[match(base$id,d$id), ]
    stopifnot(identical(d$time,base$time), identical(d$event,base$event), all(is.finite(d$risk)))
    # Group identical scores, without using outcomes to break ties.
    ord <- order(d$risk, decreasing=TRUE)
    risk <- d$risk[ord]
    group <- cumsum(c(TRUE, diff(risk) != 0))
    counts <- as.numeric(rowsum(rep(1,n), group, reorder=FALSE))
    events <- as.numeric(rowsum(event_weight[ord], group, reorder=FALSE))
    ends <- cumsum(counts)
    weights <- cumsum(events)
    x <- c(0, ends / n * 100)
    y <- c(0, weights / event_total * 100)
    stopifnot(all(diff(x)>0), all(diff(y)>=-1e-10), abs(tail(y,1)-100)<1e-9)
    # Linear segments within a tied group correspond to random selection within that group.
    fixed <- approx(x, y, xout=seq(10,100,10), ties="ordered")$y
    # Compress only horizontal interior vertices; this leaves the curve exactly unchanged.
    nonzero <- which(events > 0)
    keep <- sort(unique(c(1, length(x), nonzero, nonzero+1)))
    key <- paste(cohort,model,sep="|")
    curves[[key]] <- data.frame(Cohort=cohort, Model=model, Strategy=strategy,
      Selected_pct=x[keep], Captured_pct=y[keep])
    original <- cu[cu$Cohort==cohort & cu$Metric==paste("Top20_sensitivity",model,strategy,sep="|"), ]
    stopifnot(nrow(original)==1)
    cutoff <- as.numeric(quantile(d$risk,.8,type=7))
    flag <- d$risk >= cutoff
    old_capture <- sum(event_weight[flag]) / event_total * 100
    old_x <- mean(flag)*100
    at_old_x <- approx(x,y,xout=old_x,ties="ordered")$y
    stopifnot(abs(old_capture-original$Estimate*100)<1e-8,
              abs(old_capture-at_old_x)<1e-8)
    audits[[key]] <- data.frame(Cohort=cohort, Model=model, N=n, Horizon_years=horizon,
      Original_quantile_cutoff=cutoff, Original_selected_n=sum(flag),
      Original_selected_pct=old_x, Original_capture_pct=original$Estimate*100,
      Recomputed_original_capture_pct=old_capture, Curve_at_original_selected_pct=at_old_x,
      Fixed20_capture_pct=fixed[2], Difference_fixed20_minus_original_pp=fixed[2]-old_capture,
      Original_lower95_pct=original$Lower_95*100, Original_upper95_pct=original$Upper_95*100,
      Original_reproduction_abs_error_pp=abs(old_capture-original$Estimate*100))
    threshold_tenths <- sapply(seq(.1,1,.1), function(q) {
      cutoff_q <- as.numeric(quantile(d$risk,1-q,type=7))
      flag_q <- d$risk >= cutoff_q
      c(cutoff_q,mean(flag_q)*100,sum(event_weight[flag_q])/event_total*100)
    })
    tenths[[key]] <- data.frame(Cohort=cohort, Model=model, Horizon_years=horizon, N=n,
      Selected_population_pct=seq(10,100,10), Expected_selected_n=n*seq(.1,1,.1),
      Cumulative_cases_captured_pct=fixed,
      Cases_in_this_tenth_pct=diff(c(0,fixed)),
      Expected_IPCW_cases_in_this_tenth=diff(c(0,fixed))/100*event_total,
      Threshold_rule_risk_cutoff=threshold_tenths[1,],
      Threshold_rule_actual_selected_pct=threshold_tenths[2,],
      Threshold_rule_cases_captured_pct=threshold_tenths[3,])
  }
  cat("Verified:",cohort,"N =",n,"horizon =",horizon,"\n")
}
write.csv(do.call(rbind,curves),file.path(out,"cumulative_gains_curves.csv"),row.names=FALSE)
write.csv(do.call(rbind,audits),file.path(out,"top20_original_vs_fixed_budget_audit.csv"),row.names=FALSE)
write.csv(do.call(rbind,tenths),file.path(out,"capture_by_fraction.csv"),row.names=FALSE)
write.csv(do.call(rbind,samples),file.path(out,"cohort_audit.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"R_sessionInfo.txt"))
