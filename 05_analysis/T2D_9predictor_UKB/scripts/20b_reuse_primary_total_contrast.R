# Reuse the primary paired-bootstrap result for the identical total contrast.
# This avoids displaying different Monte Carlo intervals for the same estimate.
root<-Sys.getenv("T2D9_CODE_ROOT")
if(!exists("OUTPUT_ROOT"))source(file.path(root,"R/load_all.R"),encoding="UTF-8")
ref<-Sys.getenv("T2D9_DECOMP_REF","QDiabetesC")
out<-file.path(OUTPUT_ROOT,"19_decomposition")
per<-read_csv(file.path(out,"decomposition_by_cohort.csv"),show_col_types=FALSE)
pool<-read_csv(file.path(out,"decomposition_pooled.csv"),show_col_types=FALSE)
total<-unique(per$Step[startsWith(per$Step,"Total (")]);stopifnot(length(total)==1L)
all<-read_csv(file.path(OUTPUT_ROOT,"13_main_comparison/ALL_comparison_metrics_with_95CI.csv"),show_col_types=FALSE)
primary<-all%>%filter(Method==ref,Strategy=="S2",Metric=="Diff_vs_reference_C_index")
stopifnot(setequal(primary$Cohort,EXTERNAL_COHORTS))
audit<-list()
for(nm in EXTERNAL_COHORTS) {
  i<-which(per$Cohort==nm&per$Step==total);p<-primary[primary$Cohort==nm,]
  stopifnot(length(i)==1L,nrow(p)==1L,abs(per$Delta_C[i]+p$Estimate)<1e-12)
  audit[[nm]]<-data.frame(Cohort=nm,Estimate=per$Delta_C[i],Independent_bootstrap_L95=per$Lower_95[i],
    Independent_bootstrap_U95=per$Upper_95[i],Primary_bootstrap_L95=-p$Upper_95,Primary_bootstrap_U95=-p$Lower_95)
  per$SE[i]<-p$SE;per$Lower_95[i]<--p$Upper_95;per$Upper_95[i]<--p$Lower_95
}
meta<-read_csv(file.path(OUTPUT_ROOT,"14_meta_analysis/meta_analysis_pooled.csv"),show_col_types=FALSE)%>%
  filter(Method==ref,Strategy=="S2",Metric=="Diff_vs_reference_C_index")
stopifnot(nrow(meta)==1L)
i<-which(pool$Step==total);stopifnot(length(i)==1L)
pool$Pooled_Delta_C[i]<--meta$Pooled;pool$CI_low[i]<--meta$CI_high;pool$CI_high[i]<--meta$CI_low
pool$PI_low[i]<--meta$PI_high;pool$PI_high[i]<--meta$PI_low;pool$I2[i]<-meta$I2
per$Inference_source<-ifelse(per$Step==total,"Primary paired bootstrap (identical contrast)","Decomposition paired bootstrap")
pool$Inference_source<-ifelse(pool$Step==total,"Primary paired bootstrap (identical contrast)","Decomposition paired bootstrap")
write_csv(per,file.path(out,"decomposition_by_cohort.csv"));write_csv(pool,file.path(out,"decomposition_pooled.csv"))
audit_dir<-file.path(OUTPUT_ROOT,"audit");dir.create(audit_dir,showWarnings=FALSE)
write_csv(bind_rows(audit),file.path(audit_dir,"decomposition_total_same_contrast_check.csv"))
writeLines("Identical total contrast reuses primary paired-bootstrap intervals after point-estimate equality checks.",
  file.path(out,"TOTAL_CONTRAST_HARMONIZED.txt"))
