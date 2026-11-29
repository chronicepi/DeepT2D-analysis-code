# ============================================================================
# 区间删失数据的外部验证指标（敏感性分析）
#
# 数据：事件者 (L, R]（L=最后一次阴性，R=首次阳性，自基线起的年数）；
#       未发病者 (C, Inf)。
# 观察风险：Turnbull NPMLE（survival::survfit 的 interval2 型）。
# 每人在 t0 前发病的概率 p_i 由 NPMLE 条件概率给出：
#   R ≤ t0 → 1；L ≥ t0 → 0；L < t0 < R → [S(L) − S(t0)] / [S(L) − S(R)]。
# 在此基础上：
#   * C-index：只用先后顺序确定的配对（i 的 R ≤ j 的 L）；
#   * t0 AUC：每人以 p_i 作为病例、1−p_i 作为对照的分数权重；
#   * Brier：E[(Y − r)^2] = p(1−r)^2 + (1−p) r^2；
#   * 校准截距/斜率：按 p_i / 1−p_i 加权的堆叠 logistic 回归。
# ============================================================================

# 自编 Turnbull 自洽 EM：概率质量放在有限右端点（与 survfit 的右端点约定一致），
# 右删失者的质量可落在 +Inf；迭代上限 5000 次。
turnbull_em <- function(L, R, maxit = 5000L, tol = 1e-9) {
  fin <- is.finite(R)
  if (!any(fin)) return(list(time = 0, surv = 1, method = "em"))
  support <- sort(unique(R[fin]))
  # 只保留“最内区间”的右端点：该右端点与前一个右端点之间必须有某个左端点
  prevR <- c(-Inf, head(support, -1))
  keep <- vapply(seq_along(support), function(j) any(L >= prevR[j] & L < support[j]), logical(1))
  support <- c(support[keep], Inf)
  key <- paste(L, R)
  grp <- match(key, unique(key)); w <- tabulate(grp)
  Lu <- L[match(seq_along(w), grp)]; Ru <- R[match(seq_along(w), grp)]
  A <- outer(Lu, support, "<") & outer(Ru, support, ">=")
  A[, length(support)] <- A[, length(support)] & !is.finite(Ru)
  bad <- rowSums(A) == 0
  if (any(bad)) A[cbind(which(bad), vapply(Ru[bad], function(r) which.min(abs(support - r)), integer(1)))] <- TRUE
  p <- rep(1 / length(support), length(support))
  for (it in seq_len(maxit)) {
    den <- as.numeric(A %*% p)
    p_new <- p * as.numeric(crossprod(A, w / den)) / sum(w)
    if (max(abs(p_new - p)) < tol) { p <- p_new; break }
    p <- p_new
  }
  fin_s <- is.finite(support)
  list(time = support[fin_s], surv = 1 - cumsum(p[fin_s]), method = "em", iterations = it)
}

turnbull_fit <- function(L, R, time_limit = 5) {
  Rs <- ifelse(is.finite(R), R, NA_real_)
  # survival::survfit 的 Turnbull 在个别小子集上不收敛（死循环），限时后改用自编 EM
  setTimeLimit(elapsed = time_limit, transient = TRUE)
  on.exit(setTimeLimit(), add = TRUE)
  fit <- tryCatch(
    # 子集内无事件时 icfit 会发出无害的 min/max 空向量警告（此时 S(t)=1）
    suppressWarnings(survfit(Surv(L, Rs, type = "interval2") ~ 1)),
    error = function(e) NULL
  )
  setTimeLimit()
  if (is.null(fit)) fit <- turnbull_em(L, R)
  fit
}

# NPMLE 生存函数（右连续），t<=0 时为 1
turnbull_surv <- function(fit, t) {
  idx <- findInterval(pmax(as.numeric(t), 0), fit$time)
  s <- rep(1, length(t))
  s[idx > 0L] <- fit$surv[idx[idx > 0L]]
  s[!is.finite(s)] <- 1
  s
}

prob_event_by_t0 <- function(L, R, t0, fit) {
  p <- numeric(length(L))
  p[R <= t0] <- 1
  amb <- L < t0 & R > t0
  if (any(amb)) {
    sL <- turnbull_surv(fit, L[amb])
    st <- turnbull_surv(fit, rep(t0, sum(amb)))
    sR <- ifelse(is.finite(R[amb]), turnbull_surv(fit, R[amb]), 0)
    den <- sL - sR
    q <- ifelse(den > 1e-12, (sL - st) / den, NA_real_)
    # NPMLE 在区间内无质量时退化为区间内均匀分布
    fallback <- ifelse(is.finite(R[amb]), (t0 - L[amb]) / (R[amb] - L[amb]), 0)
    q[!is.finite(q)] <- fallback[!is.finite(q)]
    p[amb] <- pmin(pmax(q, 0), 1)
  }
  p
}

# 确定顺序配对的 C-index：O((n+e) log n) 树状数组实现
cindex_interval <- function(L, R, score) {
  n <- length(L)
  ev <- which(is.finite(R))
  if (length(ev) < 3) return(NA_real_)
  rk <- match(score, sort(unique(score)))
  m <- max(rk)
  tree <- numeric(m)
  add <- function(i) { while (i <= m) { tree[i] <<- tree[i] + 1; i <- i + bitwAnd(i, -i) } }
  prefix <- function(i) { s <- 0; while (i > 0) { s <- s + tree[i]; i <- i - bitwAnd(i, -i) }; s }
  ordL <- order(L, decreasing = TRUE)
  ordE <- ev[order(R[ev], decreasing = TRUE)]
  ptr <- 1L; added <- 0
  conc <- 0; ties <- 0; pairs <- 0
  for (i in ordE) {
    while (ptr <= n && L[ordL[ptr]] >= R[i]) { add(rk[ordL[ptr]]); added <- added + 1; ptr <- ptr + 1L }
    if (added == 0) next
    below <- prefix(rk[i] - 1L)
    equal <- prefix(rk[i]) - below
    conc <- conc + below
    ties <- ties + equal
    pairs <- pairs + added
  }
  if (pairs == 0) return(NA_real_)
  (conc + 0.5 * ties) / pairs
}

auc_interval <- function(score, p) {
  a <- weighted_auc(score, p, 1 - p)
  # 去掉“同一人同时作为病例和对照”的自配对（分数相同，记 0.5）
  num <- a * sum(p) * sum(1 - p) - 0.5 * sum(p * (1 - p))
  den <- sum(p) * sum(1 - p) - sum(p * (1 - p))
  if (den <= 0) NA_real_ else num / den
}

calibration_curve_interval <- function(L, R, risk, t0, method, bins = 10) {
  br <- unique(quantile(risk, probs = seq(0, 1, length.out = bins + 1), names = FALSE))
  if (length(br) < 3) return(NULL)
  g <- cut(risk, breaks = br, include.lowest = TRUE, labels = FALSE)
  bind_rows(lapply(sort(unique(g)), function(i) {
    idx <- which(g == i)
    fit <- tryCatch(turnbull_fit(L[idx], R[idx]), error = function(e) NULL)
    data.frame(Method = method, Bin = i, N = length(idx),
               Mean_Predicted = mean(risk[idx]),
               Observed = if (is.null(fit)) NA_real_ else 1 - turnbull_surv(fit, t0))
  }))
}

interval_metric_row <- function(L, R, score, risk, t0, method, fit = NULL) {
  if (is.null(fit)) fit <- turnbull_fit(L, R)
  p <- prob_event_by_t0(L, R, t0, fit)
  q <- qlogis(pmin(pmax(risk, 1e-6), 1 - 1e-6))
  cal <- calibration_logistic(c(rep(1L, length(p)), rep(0L, length(p))), c(p, 1 - p), c(q, q))
  obs <- 1 - turnbull_surv(fit, t0)
  data.frame(
    Method = method,
    Horizon_years = t0,
    C_index = cindex_interval(L, R, score),
    AUC_t0 = auc_interval(score, p),
    CIL_t0 = cal[["CIL"]],
    Calibration_slope_t0 = cal[["Slope"]],
    Brier_t0 = mean(p * (1 - risk)^2 + (1 - p) * risk^2),
    Mean_predicted_risk = mean(risk),
    Observed_risk_Turnbull = obs,
    OE_ratio = obs / mean(risk),
    Expected_events_by_t0 = sum(p),
    stringsAsFactors = FALSE
  )
}
