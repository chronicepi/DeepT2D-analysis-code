
qd2018A_lp <- function(age, female, bmi, eth, smoke, tds, fhdm, htn, cvd) {
  bmi <- pmin(pmax(bmi, 20), 40)
  lp <- numeric(length(age))
  f <- female == 1
  if (any(f)) {
    a1 <- (age[f] / 10)^0.5 - 2.123332023620606; a2 <- (age[f] / 10)^3 - 91.644744873046875
    b1 <- (bmi[f] / 10) - 2.571253299713135; b2 <- (bmi[f] / 10)^3 - 16.999439239501953
    ethc <- c(WhiteNA = 0, Indian = 1.0695857881565456, Pakistani = 1.3430172097414006, Bangladeshi = 1.8029022579794518,
              OtherAsian = 1.127465451770802, BlackCaribbean = 0.42146314902399101, BlackAfrican = 0.2850919645908353,
              Chinese = 0.88151087975891995, Other = 0.36605733431684873)
    smkc <- c(Non = 0, Ex = 0.065601690175059055, Light = 0.28450988673698374, Moderate = 0.3567664381700702, Heavy = 0.53595171106787753)
    lp[f] <- ethc[eth[f]] + smkc[smoke[f]] + 4.3400852699139278 * a1 - 0.0048771702696158879 * a2 +
      2.9320361259524925 * b1 - 0.04740020587484349 * b2 + 0.037340569618049151 * (tds[f] - 0.391116052865982) +
      0.17797229054586691 * cvd[f] + 0.43947582858137119 * htn[f] + 0.53133594565587339 * fhdm[f] +
      0.65531387575629452 * a1 * b1 - 0.0044719662445263054 * a2 * b1 - 0.036209657201630177 * a1 * b2 +
      0.0001185479967753342 * a2 * b2 - 0.26411714505588962 * a1 * fhdm[f] + 0.00041610258289047683 * a2 * fhdm[f]
  }
  m <- !f
  if (any(m)) {
    a1 <- log(age[m] / 10) - 1.496392488479614; a2 <- (age[m] / 10)^3 - 89.048171997070313
    b1 <- (bmi[m] / 10)^2 - 6.817805767059326; b2 <- (bmi[m] / 10)^3 - 17.801923751831055
    ethc <- c(WhiteNA = 0, Indian = 1.1000230829124793, Pakistani = 1.290384012614721, Bangladeshi = 1.6740908848727458,
              OtherAsian = 1.1400446789147816, BlackCaribbean = 0.46824681690655806, BlackAfrican = 0.69905649963015448,
              Chinese = 0.68943657127111568, Other = 0.41722228467738209)
    smkc <- c(Non = 0, Ex = 0.16387409105485573, Light = 0.31851449113958979, Moderate = 0.32207266567783432, Heavy = 0.45052437163409531)
    lp[m] <- ethc[eth[m]] + smkc[smoke[m]] + 4.4642324388691348 * a1 - 0.0040750108019255568 * a2 +
      0.95129027867120675 * b1 - 0.14352488277885475 * b2 + 0.025918182067678725 * (tds[m] - 0.515986680984497) +
      0.20269605756290021 * cvd[m] + 0.33379392183501078 * htn[m] + 0.64799284899369536 * fhdm[m] +
      0.45147599241879766 * a1 * b1 - 0.0011797722394560309 * a2 * b1 - 0.10795481262776381 * a1 * b2 +
      0.00021471509139319291 * a2 * b2 - 0.60118530429301198 * a1 * fhdm[m] + 0.00049141855940878034 * a2 * fhdm[m]
  }
  lp
}

published_scores <- function(d, cohort_name) {
  z0 <- function(v) if (v %in% names(d)) ifelse(is.na(d[[v]]), 0, as.numeric(d[[v]])) else rep(0, nrow(d))
  female <- as.numeric(d$sex_numeric == 0)
  eg <- if ("ethnic_group" %in% names(d)) as.character(d$ethnic_group) else rep("WhiteNA", nrow(d))
  qd_eth <- dplyr::recode(eg, White = "WhiteNA", South_Asian = "Indian", Black = "BlackCaribbean",
                          Chinese = "Chinese", Other = "Other", .default = "WhiteNA")
  smk3 <- if ("smoking" %in% names(d)) d$smoking else ifelse(z0("smoking_current") == 1, 2, 0)
  qd_smk <- ifelse(smk3 %in% 2, "Moderate", ifelse(smk3 %in% 1, "Ex", "Non"))
  tds <- if ("tdi" %in% names(d)) ifelse(is.na(d$tdi), 0, d$tdi) else ifelse(female == 1, 0.391116052865982, 0.515986680984497)
  parent <- z0("parent_binary")
  fam3 <- z0("family_cat3")
  htn <- z0("treated_hypertension")
  sbp <- if ("SBP" %in% names(d)) d$SBP else rep(120, nrow(d))
  black <- as.numeric(eg == "Black")
  fpg_mg <- d$glucose * 18.016; hdl_mg <- d$hdl_cholesterol * 38.67; tg_mg <- d$triglycerides * 88.57
  aric <- -9.9808 + 0.0173 * d$age + 0.4433 * black + 0.4981 * parent + 0.0880 * fpg_mg + 0.0111 * sbp +
    0.0273 * d$waist - 0.0326 * (if ("height" %in% names(d)) d$height else 168) - 0.0122 * hdl_mg + 0.00271 * tg_mg
  low_hdl <- ifelse(female == 1, hdl_mg < 50, hdl_mg < 40)
  fos <- -5.517 - 0.018 * (d$age >= 50 & d$age < 65) - 0.081 * (d$age >= 65) - 0.010 * (1 - female) +
    0.565 * parent + 0.301 * (d$BMI >= 25 & d$BMI < 30) + 0.92 * (d$BMI >= 30) + 0.498 * (sbp > 130 | htn == 1) +
    0.944 * low_hdl + 0.575 * (tg_mg >= 150) + 1.980 * (fpg_mg >= 100 & fpg_mg <= 126)
  cam <- -6.322 - 0.879 * female + 1.222 * htn + 0.063 * d$age +
    ifelse(d$BMI < 25, 0, ifelse(d$BMI < 27.5, 0.699, ifelse(d$BMI < 30, 1.97, 2.518))) +
    ifelse(fam3 == 1, 0.728, ifelse(fam3 == 2, 0.753, 0)) + ifelse(smk3 %in% 1, -0.218, ifelse(smk3 %in% 2, 0.855, 0))
  data.frame(id = d$id,
             QDiabetes_published = qd2018A_lp(d$age, female, d$BMI, qd_eth, qd_smk, tds, parent, htn, z0("baseline_cvd")),
             TOPICS6_published = topics6_lp(d),
             ARIC_published = aric, FOS_published = fos, CDRS_published = cam,
             QDiabetesC_published = qd2018C_lp(d, female, qd_eth, qd_smk, tds, parent, htn, z0("baseline_cvd"), z0("steroids"), z0("statins"),
                                               z0("atypical_antipsychotics"), z0("severe_mental_illness"), z0("pcos")),
             SAHS_published = -13.415 + 0.028 * d$age + 0.661 * female + 0.079 * fpg_mg + 0.018 * sbp - 0.039 * hdl_mg +
               0.070 * d$BMI + 0.481 * pmax(parent, as.numeric(fam3 > 0)),
             NCDRS_published = ncdrs_points(d, sbp, pmax(parent, as.numeric(fam3 > 0))),
             Kawasoe_published = -30.3726 - 0.0184 * d$age + 0.2876 * (1 - female) + 0.0905 * d$BMI + 0.1101 * fpg_mg +
               2.5471 * d$glycated_haemoglobin)
}

source(file.path(Sys.getenv("T2D9_CODE_ROOT"), "R", "vendor", "QDR2018C.R"), encoding = "UTF-8")
qd2018C_lp <- function(d, female, eth, smk, tds, fhdm, htn, cvd, ster, stat, apsy, psy, pcos) {
  hb <- pmin(pmax((d$glycated_haemoglobin - 2.152) / 0.09148, 15), 47.9)   # 模型定义域 15–<48 mmol/mol
  r <- QDR2018C(sex = ifelse(female == 1, "Female", "Male"), age = pmin(pmax(d$age, 25), 84.9), bmi = pmin(pmax(d$BMI, 9.1), 91.8),
                hba1c = hb, ethn = eth, smoke = smk, tds = pmin(pmax(tds, -8), 14), fhdm = fhdm == 1, htn = htn == 1,
                cvd = cvd == 1, ster = ster == 1, stat = stat == 1, apsy = apsy == 1, psy = psy == 1, pcos = pcos == 1 & female == 1)
  s0 <- ifelse(female == 1, 0.988788545131683, 0.981181740760803)
  log(log(1 - r / 100) / log(s0))
}

ncdrs_points <- function(d, sbp, fh) {
  a <- d$age; w <- d$waist; m <- d$sex_numeric == 1
  pa <- ifelse(a < 25, 0, ifelse(a < 35, 4, ifelse(a < 40, 8, ifelse(a < 45, 11, ifelse(a < 50, 12, ifelse(a < 55, 13,
        ifelse(a < 60, 15, ifelse(a < 65, 16, 18))))))))
  pb <- ifelse(d$BMI < 22, 0, ifelse(d$BMI < 24, 1, ifelse(d$BMI < 30, 3, 5)))
  k <- pmin(pmax(floor((w - ifelse(m, 75, 70)) / 5) + 1, 0), 5); pw <- c(0, 3, 5, 7, 8, 10)[k + 1]
  j <- pmin(pmax(floor((sbp - 110) / 10) + 1, 0), 6); ps <- c(0, 1, 3, 6, 7, 8, 10)[j + 1]
  pa + pb + pw + ps + 6 * fh + 2 * m
}

