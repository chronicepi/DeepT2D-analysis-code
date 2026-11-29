root <- Sys.getenv('T2D9_CODE_ROOT')
source(file.path(root,'R/load_all.R'),encoding='UTF-8')
source(file.path(root,'R/10_published_scores.R'),encoding='UTF-8')
out <- file.path(OUTPUT_ROOT,'modelC_audit');dir.create(out,showWarnings=FALSE)
u <- readRDS(file.path(OUTPUT_ROOT,'00_cohorts/UKB.rds'))$data
u <- prepare_comparator_data(u,load_comparator_covariates('UKB'),COHORT_AVAIL$UKB)
tabs <- list(UKB=u)
for(nm in EXTERNAL_COHORTS) tabs[[nm]] <- readRDS(file.path(OUTPUT_ROOT,'12_comparators',paste0(nm,'_common.rds')))$data
audit <- defaults <- list()
for(nm in names(tabs)) {
 d <- tabs[[nm]];hb <- (d$glycated_haemoglobin-2.152)/.09148
 tds <- if('tdi'%in%names(d)) ifelse(is.na(d$tdi),0,d$tdi) else ifelse(d$sex_numeric==0,.391116052865982,.515986680984497)
 audit[[nm]] <- data.frame(Cohort=nm,N=nrow(d),Age_outside=sum(d$age<25|d$age>=85),HbA1c_outside=sum(hb<15|hb>=48),BMI_outer_clip=sum(d$BMI<9.1|d$BMI>91.8),BMI_internal_20_40_clip=sum(d$BMI<20|d$BMI>40),Townsend_clip=sum(tds< -8|tds>14))
 for(v in c('parent_binary','treated_hypertension','baseline_cvd','steroids','statins','atypical_antipsychotics','severe_mental_illness','pcos','gestational_diabetes','learning_disability')) defaults[[length(defaults)+1]] <- data.frame(Cohort=nm,Variable=v,Defaulted=if(v%in%names(d))sum(is.na(d[[v]])) else nrow(d),Default=0)
}
write_csv(bind_rows(audit),file.path(out,'boundary_audit.csv'))
write_csv(bind_rows(defaults),file.path(out,'unavailable_predictors.csv'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
