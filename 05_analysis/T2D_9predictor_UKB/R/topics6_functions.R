# Heianza et al. Diabetologia 2012;55:3213-3223.
# DOI 10.1007/s00125-012-2712-0, Table 3, NLA+FPG+HbA1c.
# Categorical logistic coefficients and rounded integer score are distinct.
topics6_features <- function(d) {
  n <- nrow(d)
  z <- function(v) if(v %in% names(d)) {x<-as.numeric(d[[v]]);x[is.na(x)]<-0;x} else rep(0,n)
  fh <- pmax(z('parent_binary'),as.numeric(z('family_cat3')>0))
  if('family_any'%in%names(d)) {f<-d$family_any;ok<-is.finite(f);fh[ok]<-f[ok]}
  current <- if('smoking'%in%names(d)) as.numeric(z('smoking')==2) else as.numeric(z('smoking_current')==1)
  data.frame(t6_family=as.numeric(fh>0),t6_smoking=current,
    t6_bmi_mid=as.numeric(d$BMI>=23 & d$BMI<25),t6_bmi_high=as.numeric(d$BMI>=25),
    t6_fpg_mid=as.numeric(d$glucose>=5.3 & d$glucose<5.6),t6_fpg_high=as.numeric(d$glucose>=5.6),
    t6_hb_mid=as.numeric(d$glycated_haemoglobin>=5.2 & d$glycated_haemoglobin<5.6),
    t6_hb_high=as.numeric(d$glycated_haemoglobin>=5.6))
}
topics6_lp <- function(d) {
  x<-topics6_features(d)
  as.numeric(-6.569+as.matrix(x)%*%c(.661,.353,.083,.544,.680,2.244,1.174,2.541))
}
topics6_points <- function(d) as.numeric(as.matrix(topics6_features(d))%*%c(2,1,0,2,2,7,4,8))
topics6_eligible <- function(d) is.finite(d$age)&d$age>=40&d$age<=75&is.finite(d$BMI)&d$BMI>0&is.finite(d$glucose)&d$glucose>0&d$glucose<7&is.finite(d$glycated_haemoglobin)&d$glycated_haemoglobin>0&d$glycated_haemoglobin<6.5
