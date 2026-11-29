#   simplecox ensemble cox_spline_int pen_spline_int xgb_cox aorsf rsf gamboost
cmd <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- normalizePath(file.path(dirname(cmd), ".."))
Sys.setenv(T2D9_CODE_ROOT = root)
source(file.path(root, "R", "load_all.R"), encoding = "UTF-8")
suppressPackageStartupMessages(library(splines))

BENCH_DIR <- file.path(OUTPUT_ROOT, "model_benchmark")
THREADS <- env_int("T2D9_BENCH_THREADS", 12L)
dat <- read_csv(file.path(BENCH_DIR, "ukb_benchmark_data.csv"), show_col_types = FALSE,
                col_types = cols(id = col_character(), split = col_character(), .default = col_double()))
names(dat)[names(dat) == "time"] <- "diabetes_survival_time"
names(dat)[names(dat) == "event"] <- "diabetes_event"
dat$diabetes_event <- as.integer(dat$diabetes_event)
A <- dat[dat$split == "A", ]
B <- dat[dat$split == "B", ]
BT <- dat[dat$split != "A", ]

cB <- function(s) calc_cindex(B$diabetes_survival_time, B$diabetes_event, s)

save_scores <- function(name, score_BT, info = list()) {
  out <- data.frame(id = BT$id, split = BT$split, score = as.numeric(score_BT))
  write_csv(out, file.path(BENCH_DIR, "scores", paste0(name, ".csv")))
  saveRDS(info, file.path(BENCH_DIR, "scores", paste0(name, "_info.rds")))
  sB <- out$score[out$split == "B"]
  message(sprintf("[%s] B 集 C-index = %.4f", name, cB(sB)))
}

timed <- function(name, expr) {
  t0 <- Sys.time()
  force(expr)
  message(sprintf("[%s] 用时 %s", name, format(Sys.time() - t0)))
}

CONT <- c("age", MARKERS)
spline_design <- function(train, df_spline = 3) {
  bases <- lapply(CONT, function(v) ns(train[[v]], df = df_spline))
  names(bases) <- CONT
  make <- function(d) {
    sp <- do.call(cbind, lapply(CONT, function(v) {
      m <- predict(bases[[v]], d[[v]]); colnames(m) <- paste0(v, "_ns", seq_len(ncol(m))); m
    }))
    lin <- as.matrix(d[, PREDICTORS])
    pairs <- combn(PREDICTORS, 2)
    int <- sapply(seq_len(ncol(pairs)), function(k) d[[pairs[1, k]]] * d[[pairs[2, k]]])
    colnames(int) <- paste(pairs[1, ], pairs[2, ], sep = "_x_")
    cbind(sex_numeric = d$sex_numeric, sp, int)
  }
  list(make = make)
}

models <- list(
  simplecox = function() {
    b <- fit_simple_cox_bundle(A, "A")
    save_scores("simplecox", model_score(b, BT))
  },

  ensemble = function() {
    tune <- tune_model_grid(A, seed = SEED + 7919L, workers = THREADS)
    b <- fit_ensemble_bundle(A, tune, "A")
    p <- predict_ensemble_bundle(b, BT)
    save_scores("ensemble", p$score, list(selected = tune$selected))
    for (m in names(p$base_lp)) save_scores(paste0("ensemble_base_", m), p$base_lp[[m]])
  },

  cox_spline_int = function() {
    sd <- spline_design(A)
    XA <- sd$make(A)
    fit <- coxph(Surv(A$diabetes_survival_time, A$diabetes_event) ~ XA)
    beta <- coef(fit); beta[!is.finite(beta)] <- 0
    save_scores("cox_spline_int", sd$make(BT) %*% beta, list(n_coef = length(beta)))
  },

  pen_spline_int = function() {
    sd <- spline_design(A)
    XA <- sd$make(A); XB <- sd$make(B)
    y <- Surv(A$diabetes_survival_time, A$diabetes_event)
    best <- NULL
    for (alpha in c(0, 0.5, 1)) {
      fit <- glmnet_cox(XA, y, alpha = alpha, nlambda = 80, lambda.min.ratio = 1e-7)
      lp <- suppressWarnings(predict(fit, XB, type = "link"))
      cs <- apply(lp, 2, function(s) if (sd(s) < 1e-8) NA else cB(s))
      k <- which.max(cs)
      message(sprintf("  alpha=%.1f 最佳 lambda=%.2e, B C=%.4f", alpha, fit$lambda[k], cs[k]))
      if (is.null(best) || cs[k] > best$c) best <- list(c = cs[k], fit = fit, lambda = fit$lambda[k], alpha = alpha)
    }
    save_scores("pen_spline_int", glmnet_link(best$fit, sd$make(BT), best$lambda),
                list(alpha = best$alpha, lambda = best$lambda))
  },

  xgb_cox = function() {
    suppressPackageStartupMessages(library(xgboost))
    xa <- as.matrix(A[, PREDICTORS]); xb <- as.matrix(B[, PREDICTORS])
    lab <- function(d) ifelse(d$diabetes_event == 1L, d$diabetes_survival_time, -d$diabetes_survival_time)
    dA <- xgb.DMatrix(xa, label = lab(A)); dB <- xgb.DMatrix(xb, label = lab(B))
    grid <- expand.grid(max_depth = c(2, 3, 4, 6), min_child_weight = c(10, 100), eta = 0.03)
    res <- list()
    for (k in seq_len(nrow(grid))) {
      params <- list(objective = "survival:cox", eval_metric = "cox-nloglik",
                     max_depth = grid$max_depth[k], min_child_weight = grid$min_child_weight[k],
                     eta = grid$eta[k], subsample = 0.8, colsample_bytree = 0.8,
                     lambda = 1, nthread = THREADS)
      set.seed(SEED)
      m <- xgb.train(params = params, data = dA, nrounds = 4000, evals = list(val = dB),
                     early_stopping_rounds = 100, verbose = 0)
      s <- predict(m, xb, outputmargin = TRUE)
      res[[k]] <- list(model = m, c = cB(s), params = params)
      message(sprintf("  depth=%d mcw=%d  rounds=%d  B C=%.4f", grid$max_depth[k], grid$min_child_weight[k],
                      xgb.attr(m, "best_iteration"), res[[k]]$c))
    }
    best <- res[[which.max(vapply(res, `[[`, numeric(1), "c"))]]
    save_scores("xgb_cox", predict(best$model, as.matrix(BT[, PREDICTORS]), outputmargin = TRUE),
                list(params = best$params, best_iteration = xgb.attr(best$model, "best_iteration")))
  },

  aorsf = function() {
    suppressPackageStartupMessages(library(aorsf))
    d <- A[, c(PREDICTORS, "diabetes_survival_time", "diabetes_event")]
    best <- NULL
    for (leaf in c(50, 200)) {
      fit <- orsf(d, Surv(diabetes_survival_time, diabetes_event) ~ ., n_tree = 200,
                  leaf_min_obs = leaf, n_thread = THREADS, oobag_pred_type = "none")
      s <- as.numeric(predict(fit, new_data = B[, PREDICTORS], pred_type = "risk", pred_horizon = 5, n_thread = THREADS))
      c <- cB(s)
      message(sprintf("  leaf_min_obs=%d  B C=%.4f", leaf, c))
      if (is.null(best) || c > best$c) best <- list(c = c, fit = fit, leaf = leaf)
    }
    save_scores("aorsf", as.numeric(predict(best$fit, new_data = BT[, PREDICTORS], pred_type = "risk",
                                            pred_horizon = 5, n_thread = THREADS)), list(leaf = best$leaf))
  },

  rsf = function() {
    suppressPackageStartupMessages(library(ranger))
    d <- A[, c(PREDICTORS, "diabetes_survival_time", "diabetes_event")]
    fit <- ranger(Surv(diabetes_survival_time, diabetes_event) ~ ., data = d, num.trees = 300,
                  min.node.size = 200, mtry = 3, num.threads = THREADS, verbose = FALSE)
    pr <- predict(fit, BT[, PREDICTORS], num.threads = THREADS)
    k <- max(which(pr$unique.death.times <= 5))
    save_scores("rsf", pr$chf[, k])
  },

  gamboost = function() {
    suppressPackageStartupMessages(library(mboost))
    f <- as.formula(paste("Surv(diabetes_survival_time, diabetes_event) ~ bols(sex_numeric) +",
                          paste0("bbs(", CONT, ", df = 4)", collapse = " + ")))
    fit <- gamboost(f, data = A[, c(PREDICTORS, "diabetes_survival_time", "diabetes_event")],
                    family = CoxPH(), control = boost_control(mstop = 3000, nu = 0.1))
    best <- list(c = -Inf)
    for (ms in c(250, 500, 1000, 1500, 2000, 3000)) {
      s <- as.numeric(predict(fit[ms], newdata = B[, PREDICTORS]))
      c <- cB(s)
      message(sprintf("  mstop=%d  B C=%.4f", ms, c))
      if (c > best$c) best <- list(c = c, mstop = ms)
    }
    save_scores("gamboost", as.numeric(predict(fit[best$mstop], newdata = BT[, PREDICTORS])), list(mstop = best$mstop))
  }
)

todo <- commandArgs(trailingOnly = TRUE)
if (!length(todo)) todo <- names(models)
for (nm in todo) timed(nm, tryCatch(models[[nm]](), error = function(e) message(sprintf("[%s] 失败：%s", nm, conditionMessage(e)))))
