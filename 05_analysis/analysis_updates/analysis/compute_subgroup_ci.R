# Arguments: package root, completed results directory, NEW output directory.
# All relative arguments are resolved against the current working directory.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(3L,4L))
pkg <- normalizePath(args[1], winslash="/", mustWork=TRUE)
run <- normalizePath(args[2], winslash="/", mustWork=TRUE)
if (dir.exists(args[3]) || file.exists(args[3])) stop("Output already exists; choose a new directory")
dir.create(args[3], recursive=TRUE)
out <- normalizePath(args[3], winslash="/", mustWork=TRUE)
check_only <- length(args)==4L && args[4]=="--check-only"
library(survival)
library(dplyr)
library(readr)
p <- read.csv(file.path(run,"41_revision/UKB_Scotland_Wales/predictions.csv"),colClasses=c(id="character"))
models <- c("DeepT2D","ARIC","QDiabetes","FOS","CDRS","NCDRS")
d <- p[p$Method=="DeepT2D" & p$Strategy=="UK",]
u <- readRDS(file.path(run,"00_cohorts/UKB.rds"))$data
code <- file.path(pkg,"05_analysis/T2D_9predictor_UKB")
Sys.setenv(T2D9_CODE_ROOT=code,T2D9_PROJECT_ROOT=file.path(pkg,"04_data/raw"),T2D9_OUTPUT_DIR=run)
source(file.path(code,"R/00_config.R"),encoding="UTF-8")
source(file.path(code,"R/08_comparators.R"),encoding="UTF-8")
source(file.path(code,"R/10_published_scores.R"),encoding="UTF-8")
u <- u[match(d$id,u$id),]
u <- prepare_comparator_data(u,load_comparator_covariates("UKB"),COHORT_AVAIL$UKB)
stopifnot(!anyNA(u$id),!anyDuplicated(d$id))
scores <- sapply(models,function(m) {
 z <- p[p$Method==m & p$Strategy==if(m=="DeepT2D") "UK" else "published",]
 stopifnot(setequal(z$id,d$id),!anyDuplicated(z$id))
 z$risk[match(d$id,z$id)]
})
pub <- published_scores(u,"UKB")
for(m in models[-1]) scores[,m] <- pub[[paste0(m,"_published")]]
sc <- read.csv(file.path(run,"32_DeepT2D/england_model/scores/UKB_scores.csv"),colClasses=c(id="character"))
scores[,"DeepT2D"] <- sc$score[match(d$id,sc$id)]
groups <- list(sex=ifelse(u$sex_numeric==1,"Men","Women"),
 age=as.character(cut(u$age,c(-Inf,50,60,Inf),right=FALSE,labels=c("<50","50-59",">=60"))),
 bmi=as.character(cut(u$BMI,c(-Inf,25,30,Inf),right=FALSE,labels=c("<25","25-29.9",">=30"))),
 eth=ifelse(u$ethnic_group=="White","White","Non-White"))
old <- read.csv(file.path(run,"41_revision/scotland_wales_subgroups.csv"))
tasks <- unique(old[c("Subgroup","Level")])
results <- list(); differences <- list()
for (j in seq_len(nrow(tasks))) {
 g <- tasks$Subgroup[j]; level <- tasks$Level[j]
 k <- which(groups[[g]]==level); tt <- d$time[k]; ee <- d$event[k]; ss <- scores[k,,drop=FALSE]
 stat <- function(idx) vapply(seq_along(models),function(m) {
  survival::concordance(Surv(tt[idx],ee[idx]) ~ I(-ss[idx,m]))$concordance
 },numeric(1))
 pt <- stat(seq_along(k))
 ref <- old[old$Subgroup==g & old$Level==level,]
 print(data.frame(Model=models,computed=pt,original=ref$C[match(models,ref$Model)],difference=pt-ref$C[match(models,ref$Model)]))
 stopifnot(all(ref$N==length(k)),max(abs(pt-ref$C[match(models,ref$Model)]))<1e-10)
 if (check_only) next
 set.seed(20261107+j)
 bs <- replicate(1000,stat(sample.int(length(k),replace=TRUE)))
 stopifnot(all(is.finite(bs)))
 ci <- t(apply(bs,1,quantile,c(.025,.975)))
 results[[j]] <- data.frame(Subgroup=g,Level=level,N=length(k),Events=sum(ee),Events_5y=sum(ee==1 & tt<=5),Model=models,C=pt,Lower_95=ci[,1],Upper_95=ci[,2],Bootstrap_valid=1000)
 delta <- bs[1,]-t(bs[-1,,drop=FALSE])
 dc <- apply(delta,2,quantile,c(.025,.975))
 differences[[j]] <- data.frame(Subgroup=g,Level=level,Comparator=models[-1],Difference=pt[1]-pt[-1],Lower_95=dc[1,],Upper_95=dc[2,])
 cat(j,"/",nrow(tasks),g,level,"completed\n"); flush.console()
 write.csv(do.call(rbind,results),file.path(out,"subgroup_C_95CI.csv"),row.names=FALSE)
 write.csv(do.call(rbind,differences),file.path(out,"subgroup_paired_differences.csv"),row.names=FALSE)
}
if (check_only) { cat("Verified all 60 point estimates; bootstrap not run.\n"); quit(status=0) }
writeLines(capture.output(sessionInfo()),file.path(out,"R_sessionInfo.txt"))
writeLines("1000 paired participant bootstrap samples per subgroup; seed 20261107 + subgroup index; percentile 95% CI; full follow-up C statistic, matching original analysis; no model retraining. All 60 point estimates match original within 1e-10.",file.path(out,"analysis_notes.txt"))
