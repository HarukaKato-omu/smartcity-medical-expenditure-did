# ==============================================================================
# did_functions.R (v1.0.0)
#
# Functions for the person-level difference-in-differences (DID) evaluation of
# a smart city project through residents' medical expenditure. Sourced by
# did_medical_expenditure_pipeline.R, which reads the data and calls them.
#
# Required package: data.table. The event study and the fixed-effects models
# are computed by feols2() below; the pipeline can use fixest instead on request
# (options(DID_USE_FIXEST = TRUE)).
#
# CONTENTS
#   1. Covariate cells
#   2. Doubly robust DID (cell version est_cells(); row version est_drdid())
#   3. Person-level pre- and post-period means
#   4. Estimation and placebo inference (run_did(), run_did_rows())
#   5. Event study and fixed-effects models (feols2(), event_study())
# ==============================================================================
suppressPackageStartupMessages(library(data.table))

T0    <- 2021L * 12L + 9L    # policy onset (September 2021) as a running month index: year x 12 + month
ym_index <- function(ym) as.integer(substr(ym, 1, 4)) * 12L + as.integer(substr(ym, 6, 7))   # "YYYY-MM" -> index
mi <- function(y, m) as.integer(y) * 12L + as.integer(m)                                     # (year, month) -> index

# ------------------------------------------------------------------------------ 1. Covariate cells
#   D: table of discrete covariates (one row per person). Persons with the same
#   combination of values form one cell.
#   Returns  cell: cell number of each person; Zc: cell-level design matrix
#   (intercept + dummies of each variable, no interactions); K: number of cells.
make_cells <- function(D) {
  D <- as.data.table(D); key <- unique(D); setkeyv(key, names(D)); key[, cell := .I]
  cell <- key[D, on = names(D), cell]
  vary <- names(D)[vapply(names(D), function(v) uniqueN(key[[v]]) > 1L, logical(1))]   # a variable with a single value cannot be a dummy
  Zc <- if (length(vary)) model.matrix(as.formula(paste("~", paste(sprintf("factor(%s)", vary), collapse = " + "))), key) else matrix(1, nrow(key), 1)
  list(cell = cell, Zc = Zc, K = nrow(key), key = key)
}
# Number of persons n and sum of changes S (K x number of outcomes) by cell
cell_tab <- function(cl, idx, DY) {
  S <- matrix(0, cl$K, ncol(DY), dimnames = list(NULL, colnames(DY))); rs <- rowsum(DY[idx, , drop = FALSE], cl$cell[idx])
  S[as.integer(rownames(rs)), ] <- rs
  list(n = tabulate(cl$cell[idx], cl$K), S = S)
}

# ------------------------------------------------------------------------------ 2. Doubly robust DID
#   Two-period panel estimator of Sant'Anna and Zhao (2020), Equation (1) of
#   the article. For the person-level change DY = (post-period mean) - (pre-period mean):
#     (a) propensity score ps = P(Toyono | covariates), logistic regression;
#     (b) regression of DY on the covariates among the controls only, used to
#         predict every person's change "had they been a control";
#     (c) residuals DY - prediction, averaged over Toyono residents and, with
#         weights ps / (1 - ps), over the controls; the estimate is the difference.
#   Because all covariates are discrete, the cell version replaces (a) and (b)
#   by weighted computations on cells. It gives the same values as row-wise
#   glm() / lm() and is several hundred times faster.
logit_cells <- function(Z, n1, n0) {                     # cell c holds n1[c] exposed and n0[c] control persons; maximum likelihood by Newton's method
  b <- numeric(ncol(Z)); n <- n1 + n0; eta <- function(b) pmax(pmin(as.numeric(Z %*% b), 30), -30)
  for (i in seq_len(100)) {
    mu <- plogis(eta(b)); H <- crossprod(Z, Z * (n * mu * (1 - mu))) + diag(1e-8, ncol(Z))   # 1e-8 stabilizes placebo draws in which a covariate level has no exposed person
    st <- as.numeric(solve(H, crossprod(Z, n1 - n * mu))); b <- b + st
    if (max(abs(st)) < 1e-10) break
  }
  plogis(eta(b))
}
est_cells <- function(Z, n1, S1, n0, S0) {
  ps   <- logit_cells(Z, n1, n0); odds <- ps / (1 - ps)                  # (a)
  beta <- solve(crossprod(Z, Z * n0), crossprod(Z, S0))                  # (b) least squares among the controls (weighted by cell size)
  pred <- Z %*% beta                                                     #     predicted change by cell
  att  <- colSums(S1 - n1 * pred) / sum(n1) - colSums(odds * (S0 - n0 * pred)) / sum(odds * n0)   # (c)
  list(att = att, ps = ps)
}
# Row version (for the sensitivity analysis with continuous covariates; X is a numeric matrix)
logit_ps <- function(Z, d) {
  b <- numeric(ncol(Z))
  for (i in seq_len(100)) {
    mu <- plogis(pmax(pmin(as.numeric(Z %*% b), 30), -30)); st <- as.numeric(solve(crossprod(Z, Z * (mu * (1 - mu))) + diag(1e-8, ncol(Z)), crossprod(Z, d - mu))); b <- b + st
    if (max(abs(st)) < 1e-10) break
  }
  plogis(pmax(pmin(as.numeric(Z %*% b), 30), -30))
}
est_drdid <- function(d, X, DY) {
  Z <- cbind(1, scale(X)); ps <- logit_ps(Z, d); Z0 <- Z[d == 0, , drop = FALSE]
  R <- DY - Z %*% solve(crossprod(Z0), crossprod(Z0, DY[d == 0, , drop = FALSE])); w0 <- ps * (1 - d) / (1 - ps)
  colSums(d * R) / sum(d) - colSums(w0 * R) / sum(w0)
}

# ------------------------------------------------------------------------------ 3. Person-level pre- and post-period means
#   panel: person x month (person_id, a 0/1 column postcol, outcome columns).
#   Keeps persons with at least min_m months on each side.
person_table <- function(panel, cols, postcol = "post", min_m = 1L) {
  pm  <- panel[, c(list(n_m = .N), lapply(.SD, mean)), by = c("person_id", postcol), .SDcols = cols]
  pre <- pm[get(postcol) == 0 & n_m >= min_m]; pst <- pm[get(postcol) == 1 & n_m >= min_m]; setkey(pre, person_id); setkey(pst, person_id)
  ids <- intersect(pre$person_id, pst$person_id)
  list(ids = ids, PRE = as.matrix(pre[.(ids), ..cols]), POST = as.matrix(pst[.(ids), ..cols]), n_pre = pre[.(ids), n_m], n_post = pst[.(ids), n_m])
}

# ------------------------------------------------------------------------------ 4. Estimation and placebo inference
#   Only one municipality was treated, so person-level sampling error alone
#   understates uncertainty. Intervals and p-values are derived from placebo
#   estimates at postal-code scale (columns dist_* in the outputs):
#     the postal codes of each control municipality are bundled into
#     pseudo-districts at least as large as the exposure group
#     (make_districts() below). From each pseudo-district, as many persons as in
#     the exposure group are drawn without replacement and treated as a placebo
#     exposure group; all controls outside that district serve as its controls,
#     and the same estimator is applied (n_dist draws per district).
#     95% CI = estimate - (97.5th, 2.5th percentile of the placebo distribution).
#     p = 2 x min{ P(placebo <= estimate), P(placebo >= estimate) }, with the estimate itself counted once.
#   The interval and the p-value use the same tails of the same distribution, so
#   an interval that excludes zero corresponds to p < 0.05.
p_equal_tail <- function(plac, a) min(1, 2 * min((1 + sum(plac <= a)) / (length(plac) + 1), (1 + sum(plac >= a)) / (length(plac) + 1)))
# Pseudo-districts: within each municipality, postal codes are sorted in
#   numerical order and a district is closed each time the running total reaches
#   nT persons (a remainder is added to the preceding district). Municipalities
#   with fewer than nT persons cannot form a district and are not used.
make_districts <- function(city, postal, i0, nT) {
  out <- list()
  for (cj in sort(unique(city[i0]))) {
    ii <- i0[city[i0] == cj]; sp <- split(ii, postal[ii]); sp <- sp[order(names(sp))]; cur <- integer(0); blk <- list()
    for (k in seq_along(sp)) { cur <- c(cur, sp[[k]]); if (length(cur) >= nT) { blk[[length(blk) + 1]] <- cur; cur <- integer(0) } }
    if (length(cur)) { if (length(blk)) blk[[length(blk)]] <- c(blk[[length(blk)]], cur) else blk[[1]] <- cur }
    out <- c(out, blk)
  }
  out[vapply(out, length, integer(1)) >= nT]
}
#   B: one row per person (person_id, treat, city_code, postal_code, covariates);
#   PRE / POST: matrices of period means in the same row order; covs: names of
#   the discrete covariates; tag: label written to the "part" column.
#   n_skip: see skip_placebo_draws() below (0 except in the main analysis).
run_did_core <- function(B, PRE, POST, covs, tag, n_dist = 0L, n_skip = 0L, DY = POST - PRE) {
  ycols <- colnames(DY); d <- B$treat; city <- B$city_code; cl <- make_cells(B[, ..covs]); Z <- cl$Zc
  i1 <- which(d == 1); i0 <- which(d == 0); nT <- length(i1); t1 <- cell_tab(cl, i1, DY); t0 <- cell_tab(cl, i0, DY)
  main <- est_cells(Z, t1$n, t1$S, t0$n, t0$S); att <- main$att
  cities <- sort(unique(city[i0]))
  for (cj in cities) { m <- sum(city[i0] == cj); for (k in seq_len(n_skip)) sample.int(m, nT, TRUE) }   # advances the random-number stream only
  # Postal-code-scale placebo: for each pseudo-district, draw as many persons as in the exposure group
  # without replacement and compare them with all controls outside that district
  dl <- if (n_dist > 0) make_districts(city, B$postal_code, i0, nT) else list()
  dist <- matrix(NA_real_, length(dl) * n_dist, length(ycols)); r <- 0L
  for (ij in dl) { tj <- cell_tab(cl, ij, DY); no <- t0$n - tj$n; So <- t0$S - tj$S     # no, So: all controls outside the district
    for (k in seq_len(n_dist)) { a <- cell_tab(cl, ij[sample.int(length(ij), nT)], DY); r <- r + 1L; dist[r, ] <- est_cells(Z, a$n, a$S, no, So)$att } }
  q <- function(v, pr) if (length(v)) quantile(v, pr, names = FALSE) else NA_real_
  res <- rbindlist(lapply(seq_along(ycols), function(j) data.table(
    part = tag, outcome = ycols[j], n_treat = nT, n_ctrl = length(i0),
    pre_T = mean(PRE[i1, j]), post_T = mean(POST[i1, j]), pre_C = mean(PRE[i0, j]), post_C = mean(POST[i0, j]),
    did_raw = mean(DY[i1, j]) - mean(DY[i0, j]), drdid = att[j],
    dist_lo = att[j] - q(dist[, j], .975), dist_hi = att[j] - q(dist[, j], .025), dist_p = if (nrow(dist)) p_equal_tail(dist[, j], att[j]) else NA_real_,
    dist_sd = if (nrow(dist)) sd(dist[, j]) else NA_real_, n_districts = length(dl))))
  w <- ifelse(d == 1, 1, (main$ps / (1 - main$ps))[cl$cell])              # weights for the event study (Toyono 1; controls ps / (1 - ps))
  list(summary = res, weights = data.table(person_id = B$person_id, w = w, key = "person_id"), cities = cities,
       cl = cl, d = d, DY = DY, PRE = PRE, POST = POST, B = B, att = att, dist = dist)
}
#   panel: person x month; P: person table keyed by person_id.
run_did <- function(panel, P, ycols, covs, tag, n_dist = 0L, postcol = "post", min_m = 1L, n_skip = 0L) {
  pt <- person_table(panel, ycols, postcol, min_m); run_did_core(P[.(pt$ids)], pt$PRE, pt$POST, covs, tag, n_dist, n_skip)
}
# Row-version estimate with the same placebo inference (for the sensitivity analysis with continuous covariates; slow, so fewer draws)
run_did_rows <- function(B, DY, X, tag, n_dist = 0L) {
  d <- B$treat; city <- B$city_code; att <- est_drdid(d, X, DY); i1 <- which(d == 1); i0 <- which(d == 0); nT <- length(i1); dist <- NULL
  one <- function(pick, io) { ix <- c(pick, io); est_drdid(rep(c(1, 0), c(length(pick), length(io))), X[ix, , drop = FALSE], DY[ix, , drop = FALSE]) }
  dl <- if (n_dist > 0) make_districts(city, B$postal_code, i0, nT) else list()
  for (ij in dl) { io <- setdiff(i0, ij)
    for (k in seq_len(n_dist)) dist <- rbind(dist, one(ij[sample.int(length(ij), nT)], io)) }
  qq <- function(m, j, pr) if (is.null(m)) NA_real_ else quantile(m[, j], pr, names = FALSE)
  rbindlist(lapply(seq_len(ncol(DY)), function(j) data.table(spec = tag, outcome = colnames(DY)[j], n_treat = nT, n_ctrl = length(i0), est = att[j],
    dist_lo = att[j] - qq(dist, j, .975), dist_hi = att[j] - qq(dist, j, .025), dist_p = if (is.null(dist)) NA_real_ else p_equal_tail(dist[, j], att[j]), n_districts = length(dl))))
}
# skip_placebo_draws(): advances the random-number stream by the draws that a pseudo-district placebo for the
#   cohort B would use, without estimating anything.
#   All placebo draws of the pipeline come from one stream in a fixed order. The internal version that produced
#   the article's values also drew placebos for a few specifications that the article does not report: a
#   municipality-scale placebo in the main analysis (n_skip draws per control municipality in run_did_core()),
#   two sensitivity analyses and a second run of the main specification. Those estimates are not computed here; only their draws are skipped, so that
#   the stream, and with it the reported intervals and p-values, stays as in the article.
skip_placebo_draws <- function(B, n_dist) {
  i0 <- which(B$treat == 0); nT <- sum(B$treat == 1)
  for (ij in make_districts(B$city_code, B$postal_code, i0, nT)) for (k in seq_len(n_dist)) sample.int(length(ij), nT)
  invisible(NULL)
}

# ------------------------------------------------------------------------------ 5. Event study and fixed-effects models
#   Equation (2) of the article:
#     y_it = person fixed effect + month fixed effect + sum_k beta_k (Toyono x six-month bin k) + error,
#   with the six months before policy onset (k = -1) as the reference and the
#   weights ps / (1 - ps) for the controls. Standard errors are clustered by
#   person: they reflect person-level sampling error only and do not include
#   the uncertainty from having a single treated municipality.
#
# feols2(): weighted least squares with two sets of fixed effects (person id and
#   tt, e.g. month), for environments without fixest; the same model as
#   fixest::feols(y ~ x | id + tt, weights, cluster = ~id).
#   The fixed effects are removed by alternately subtracting weighted group
#   means until convergence (alternating projections); the coefficients are
#   then estimated from the remaining variation.
#   Standard errors: sandwich variance clustered by person, with the small-sample
#   factor G/(G-1) x (N-1)/(N-K), where K = number of coefficients + number of
#   levels of tt - 1 (the person fixed effects are nested in the clusters and are not counted).
#   Y: outcomes (matrix, one column each); X: regressors (matrix); w: weights.
#   Returns coef (regressors x outcomes) and V (one variance-covariance matrix per outcome).
feols2 <- function(Y, X, id, tt, w = rep(1, nrow(X)), tol = 1e-9, maxit = 5000L) {
  f1 <- as.integer(factor(id)); f2 <- as.integer(factor(tt)); w1 <- rowsum(w, f1)[, 1]; w2 <- rowsum(w, f2)[, 1]; sw <- sum(w)
  dm <- function(v) { s0 <- sqrt(sum(w * v^2) / sw); if (s0 == 0) return(v)
    for (it in seq_len(maxit)) { v1 <- v - (rowsum(v * w, f1)[, 1] / w1)[f1]; v1 <- v1 - (rowsum(v1 * w, f2)[, 1] / w2)[f2]
      d <- sqrt(sum(w * (v1 - v)^2) / sw); v <- v1; if (d < tol * s0) break }
    if (it == maxit) warning("feols2: demeaning of the fixed effects did not converge"); v }
  Yd <- apply(Y, 2, dm); Xd <- apply(X, 2, dm); A <- solve(crossprod(Xd * w, Xd)); B <- A %*% crossprod(Xd * w, Yd)
  G <- length(w1); N <- nrow(Xd); K <- ncol(Xd) + length(w2) - 1; adj <- G / (G - 1) * (N - 1) / (N - K)
  V <- lapply(seq_len(ncol(Yd)), function(j) { e <- Yd[, j] - as.numeric(Xd %*% B[, j]); Sg <- rowsum(Xd * (w * e), f1); A %*% crossprod(Sg) %*% A * adj })
  list(coef = B, V = V)
}

# event_study(): difference between Toyono and the controls by six-month bin.
#   panel: person x month; wt: the weights returned by run_did() (person_id, w);
#   ycols: outcomes. pretrend_p is the joint (Wald) test that all pre-period
#   coefficients equal zero. fx = TRUE uses fixest instead of feols2().
event_study <- function(panel, wt, ycols, tag = "", fx = FALSE) {
  dt <- panel[person_id %in% wt$person_id]; dt <- dt[, k := as.integer(floor((t - T0) / 6))][, w := wt[.(dt$person_id), w]]
  if (!fx) { ks <- setdiff(sort(unique(dt$k)), -1L); X <- sapply(ks, function(kk) as.numeric(dt$k == kk & dt$treat == 1)); fit <- feols2(as.matrix(dt[, ..ycols]), X, dt$person_id, dt$t, dt$w) }
  rbindlist(lapply(seq_along(ycols), function(j) { y <- ycols[j]
    if (fx) { m  <- fixest::feols(as.formula(sprintf("%s ~ i(k, treat, ref = -1) | person_id + t", y)), data = dt, weights = ~w, cluster = ~person_id)
              ct <- as.data.table(fixest::coeftable(m), keep.rownames = "term"); kk <- as.integer(sub("k::(-?[0-9]+):treat", "\\1", ct$term)); b <- ct$Estimate; V <- vcov(m)
    } else  { kk <- ks; b <- fit$coef[, j]; V <- fit$V[[j]] }
    pre <- which(kk < 0); pt <- pchisq(as.numeric(t(b[pre]) %*% solve(V[pre, pre, drop = FALSE]) %*% b[pre]), length(pre), lower.tail = FALSE)
    rbind(data.table(part = tag, outcome = y, k = kk, beta = as.numeric(b), se = sqrt(diag(V)), pretrend_p = pt),
          data.table(part = tag, outcome = y, k = -1L, beta = 0, se = 0, pretrend_p = pt))[order(k)] }))
}
