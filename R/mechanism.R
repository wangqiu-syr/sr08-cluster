# mechanism.R
# Mechanism runs: simulation test of the SR08 bias formula when the C2 - C1 gap varies by school.
# Sources R/sr08_cluster.R and does
# not edit it: every replication runs cl_rep() unchanged, then rebuilds from the same inputs
# the few quantities the formula needs. Guards stop the run if the rebuild drifts from cl_rep().
# Notation: SR08 (T, C1, C2), school k. Author: Qiu Wang. License: MIT.
#
# Formula under test. pi = share of treated units matched to C2; u = C2 - C1 gap net of d;
# ubar_v = mean u over the C2-matched treated units; ubar_w = mean u over the C1:C2 pairs.
#   SR08 error = -pi * (ubar_v - ubar_w)  +  terms free of u   (exact, per replication)
# Here u = v_j - v_k (C2 school j, treated school k), so
#   -pi * (ubar_v - ubar_w) = pi * sum_k (a_k - b_k) v_k  -  pi * sum_j (c_j - e_j) v2_j
#   a_k, b_k: school k's share of the C2-matched units / of the C1:C2 pairs (by C1 school);
#   c_j, e_j: C2 school j's share of the C2 twins of those two groups.
# If v is independent of the matches: Var = pi^2 tau2 [sum (a-b)^2 + sum (c-e)^2] (V_true).
# SR08's interval counts u as unit noise, about pi^2 * 2 tau2 * (1/n_v + 1/n_w) (V_counted), so
# true / counted = deff_u = (deff_T + deff_C2) / 2, deff_T = sum (a-b)^2 / (1/n_v + 1/n_w),
# deff_C2 = sum (c-e)^2 / (same): the design effects of the school-offset term (the per-replication
# files keep the older names D, D2 and D_eq).
# With equal school sizes and within-school matching, deff_T = n Var_k(pi_k) / (pi (1 - pi)) (D_eq)
# and the treated-school part of the bias is (1/K) sum_k (pi_k - pi) v_k / (1 - pi) (covform).
# Code tau2 is the variance of each school offset (tau^2 in the report).
#
# Per-replication output (saved for every setting): all cl_rep() columns (q, se for SR08 and
# the clustered estimator, d-hat, true gap, ...) plus the formula terms below, D, D2, V_true,
# V_counted, school shares summaries, and a treated-school cluster bootstrap of the plug-in SR08
# estimate (SE, normal and percentile coverage). Indices the report computes: bias of the paired
# difference q(tau2) - q(0) with MCSE, variance ratio with MCSE, coverage (SR08, clustered,
# bootstrap) with MCSE, predicted coverage, and exact-identity residuals.
#
# Usage (from the repo root):
#   Rscript R/mechanism.R identities        exact identities, 32 settings x 20 reps (about a minute)
#   Rscript R/mechanism.R smoke             runner + report on 12 settings x 50 reps
#   Rscript R/mechanism.R offsets           432 settings x 2,000 reps (about 3 h 50 min on 13 workers;
#                                           33-61 s per setting, 56 MB of random numbers per worker)
#   Rscript R/mechanism.R smoke2            tau1_c2share runner + report on 9 settings x 50 reps
#   Rscript R/mechanism.R tau1_c2share [w]  324 settings x 2,000 reps on w workers (default 4): tau2 = 1,
#                                           and offsets tied to the C2 share; see c23_grid2()
#   Rscript R/mechanism.R smoke3            curved_gap runner + report on 8 settings x 50 reps
#   Rscript R/mechanism.R curved_gap [w]    288 settings x 2,000 reps, C2 outcomes + dq x^2; see c23_grid3()
#   Rscript R/mechanism.R report3 [dir]     curved-gap report (default curved_gap)
#   Rscript R/mechanism.R smoke4            school_size runner + report on 6 settings x 50 reps
#   Rscript R/mechanism.R school_size [w]   576 settings x 2,000 reps, n 6-30, ratio .5-5; see c23_grid4()
#   Rscript R/mechanism.R report [dir]      predictions first, then observed results (default offsets)
#   Run time: about 200 s per setting per worker at 2,000 reps (tau1_c2share: 324 settings, 2.1 h on 9 workers).

if (!exists("cl_rep")) source(file.path("R", "sr08_cluster.R"))

## ---- Grid -------------------------------------------------------------------------------------
## d0 = d1 = 0 (no X-dependent gap, so SR08's own d1 bias is absent), Nt = 200, B = 1, a = 0 with
## r2 = .5 (Y linear in X plus student noise), within-school matching. base_id selects the MI
## stream: the sr08_grid() row with ratio 2 and the same s2t. Cells that differ only in tau2 share
## it, and matching uses only X, so they share X draws, matches, noise and MI draws (paired design).
c23_grid <- function(tau2 = c(0, .1, .25), rho = c(0, .5), s2t = c(.5, 1, 1.5), icc_x = c(0, .2),
                     ratio = c(.5, 1, 2), n = c(10, 20), M = c(5, Inf), Nt = 200, r2 = .5, Nt_base = Nt) {
  f <- expand.grid(tau2 = tau2, rho = rho, s2t = s2t, icc_x = icc_x, ratio = ratio, n = n, M = M,
                   KEEP.OUT.ATTRS = FALSE)
  g <- data.frame(d0 = 0, d1 = 0, Nt = Nt, ratio = f$ratio, B = 1, s2t = f$s2t, a = 0, n = f$n,
                  M = f$M, icc_x = f$icc_x, tau2 = f$tau2, sig2_e = 0, rho = f$rho, within = TRUE, r2 = r2)
  sg <- sr08_grid()
  g$base_id <- vapply(g$s2t, function(v)
    which(sg$d1 == 0 & sg$Nt == Nt_base & sg$ratio == 2 & sg$B == 1 & sg$s2t == v & sg$a == 0), 1L)
  g$cell <- paste(g$rho, g$s2t, g$icc_x, g$ratio, g$n, g$M, sep = "|")
  stopifnot(all(Nt %% g$n == 0), all((g$ratio * g$n) %% 1 == 0))
  g
}

## ---- Grid for tau1_c2share -------------------------------------
## A. tau2 = 1: school ICC of Y about .25-.5 (var(Y_C1) = 2(2 - s2t) at r2 = .5).
##    rho = 0 at ICC_x 0 and .2; rho = .5 at ICC_x .2 (at ICC_x 0 it is rho = 0).
## B. Offsets tied to local scarcity: with rho = 0, zv_k becomes r_pi z_k + sqrt(1 - r_pi^2) zv_k,
##    z_k = pi_k standardized across schools (c23_zpi). r_pi = .5, tau2 = .25 and 1.
## One tau2 = 0 row per (s2t, ICC_x, ratio, n, M), column pair, is the paired baseline for both.
c23_grid2 <- function() {
  z <- c23_grid(tau2 = 0, rho = 0); z$r_pi <- 0
  a <- c23_grid(tau2 = 1); a <- a[!(a$rho > 0 & a$icc_x == 0), ]; a$r_pi <- 0
  b <- c23_grid(tau2 = c(.25, 1), rho = 0); b$r_pi <- .5
  g <- rbind(z, a, b); rownames(g) <- NULL
  g$pair <- paste(g$s2t, g$icc_x, g$ratio, g$n, g$M, sep = "|")
  g$cell <- paste(g$rho, g$r_pi, g$pair, sep = "|")
  g
}

## ---- Grid for curved_gap ---------------------------------
## C2 outcomes get + dq x^2 (cl_rep's dq), so the C2 - C1 gap is not linear in x. dq = .1 and .25 at
## tau2 = 0, and dq = .25 at tau2 = .25; rho = 0. Paired baseline: the dq = 0, tau2 = 0 row of the same
## (s2t, ICC_x, ratio, n, M). Same streams as offsets and tau1_c2share, so the baselines reproduce the tau2 = 0 rows of tau1_c2share.
c23_grid3 <- function() {
  b <- c23_grid(tau2 = 0, rho = 0)
  g <- rbind(transform(b, dq = 0), transform(b, dq = .1), transform(b, dq = .25),
             transform(c23_grid(tau2 = .25, rho = 0), dq = .25))
  rownames(g) <- NULL
  g$pair <- paste(g$s2t, g$icc_x, g$ratio, g$n, g$M, sep = "|")
  g$cell <- paste(g$tau2, g$dq, g$pair, sep = "|")
  g
}

## ---- Grid for school_size --------------------------
## School sizes n = 6, 10, 18, 30 and C1/T ratios .5, 1, 2, 5, with Nt = 180 so every n divides it and
## ratio * n is whole (size 6, not 5, for that reason). Uses the first 180 treated draws of
## the Nt = 200 streams. n = 6 gives 30 schools, so cl_rng(maxK = 30): the school and noise draws
## differ from the other mechanism runs, and the tau2 = 0 baselines are rerun here. tau2 = 0, .25, 1; rho = 0.
c23_grid4 <- function()
  c23_grid(tau2 = c(0, .25, 1), rho = 0, ratio = c(.5, 1, 2, 5), n = c(6, 10, 18, 30), Nt = 180, Nt_base = 200)

## ---- One replication: the formula's terms -------------------------------------------------------
## Same inputs as cl_rep(), plus its output r1. Uses no global random numbers; the bootstrap
## draws come from stream st3.
## Schools, X and the T -> C1 matches, as in cl_rep(). Matching uses X only, so it is known before Y.
c23_match <- function(zt, zc, zb, s, caliper_sd = 0.2) {
  Nt <- length(zt); Nc <- length(zc)
  skt <- ceiling(seq_len(Nt) / s$n); skc <- ceiling(seq_len(Nc) / (s$ratio * s$n)); K <- max(skt)
  if (s$icc_x > 0) {
    zt <- sqrt(1 - s$icc_x) * zt + sqrt(s$icc_x) * zb[skt]
    zc <- sqrt(1 - s$icc_x) * zc + sqrt(s$icc_x) * zb[skc]
  }
  xt <- s$B / 2 + sqrt(s$s2t) * zt; xc <- -s$B / 2 + sqrt(2 - s$s2t) * zc
  cal <- caliper_sd * sd(xt)
  if (isTRUE(s$within)) {
    m <- rep(NA_integer_, Nt)
    for (k in seq_len(K)) { it <- which(skt == k); ic <- which(skc == k)
      if (length(ic)) m[it] <- ic[greedy_caliper(xt[it], xc[ic], cal)] }
  } else m <- greedy_caliper(xt, xc, cal)
  list(Nt = Nt, Nc = Nc, skt = skt, skc = skc, K = K, xt = xt, xc = xc, m = m)
}
## Each school's share of treated units sent to C2 (pi_k), standardized across the K schools.
c23_zpi <- function(skt, has1, K) {
  pi_k <- tabulate(skt[!has1], K) / tabulate(skt, K)
  dv <- pi_k - mean(pi_k); sdv <- sqrt(mean(dv^2))
  if (sdv > 0) dv / sdv else numeric(K)
}

c23_extra <- function(zt, zc, zb, zv, zv2, u2, et, ec, e2, s, r1, st3, nboot = 200,
                      caliper_sd = 0.2, a0 = "stuart") {
  if (!is.null(s$r2) && !is.na(s$r2)) { a0 <- "linear"; s$sig2_e <- cl_sig2e(s) }
  mm <- c23_match(zt, zc, zb, s, caliper_sd)
  Nt <- mm$Nt; Nc <- mm$Nc; skt <- mm$skt; skc <- mm$skc; K <- mm$K; xt <- mm$xt; xc <- mm$xc; m <- mm$m
  my <- function(x, D) mu_y(x, s$a, s$d0, s$d1, D = D, a0 = a0)
  has_v <- s$tau2 > 0; addv <- has_v || s$sig2_e > 0; se_e <- sqrt(s$sig2_e)
  v_loc <- if (has_v) sqrt(s$tau2) * (s$rho * zb[seq_len(K)] + sqrt(1 - s$rho^2) * zv[seq_len(K)]) else rep(0, K)
  yt <- my(xt, 0); yc1 <- my(xc, 0)
  if (addv) { yt <- yt + v_loc[skt] + se_e * et; yc1 <- yc1 + v_loc[skc] + se_e * ec }
  has1 <- !is.na(m); kc <- m[has1]; nk <- length(kc); nu <- sum(!has1)
  sch2 <- if (is.finite(s$M)) ceiling(u2[seq_len(nk + nu)] * s$M) else seq_len(nk + nu)
  v2 <- if (has_v) sqrt(s$tau2) * zv2[sch2] else rep(0, nk + nu)
  tw <- which(has1); tv <- which(!has1)              # treated units matched in C1 / sent to C2
  iw <- seq_len(nk); iv <- nk + seq_len(nu)           # C2 twins: of the C1:C2 pairs / of tv
  stopifnot(length(sch2) == nk + nu, length(v2) == nk + nu, length(tw) == nk, length(tv) == nu,
            length(v_loc) == K, max(skc) == K, length(yt) == Nt, length(yc1) == Nc)
  dqv <- if (is.null(s$dq)) 0 else s$dq                             # curved gap: C2 outcomes + dq x^2, as in cl_rep()
  y1w <- yc1[kc]                                                    # C1 side of the pairs
  y2w <- my(xc[kc], 1) + dqv * xc[kc]^2 + (if (addv) v2[iw] + se_e * e2[iw] else 0)  # their C2 twins
  y2v <- my(xt[tv], 1) + dqv * xt[tv]^2 + (if (addv) v2[iv] + se_e * e2[iv] else 0)  # C2 twins of tv
  yt_ord <- c(yt[tw], yt[tv])
  dhat <- if (nk) mean(y2w - y1w) else NA_real_   # exact twins: OLS d-hat = mean pair difference
  q_plug <- mean(yt_ord) - mean(c(y1w, y2v - dhat))

  ## Guards: the rebuild must reproduce cl_rep()'s outputs.
  q_unadj <- mean(yt_ord) - mean(c(y1w, y2v))
  d_true <- if (nu) mean(s$d0 + s$d1 * xt[tv] + v2[iv] - v_loc[skt[tv]]) else NA_real_
  gap <- c(pct_c1 = abs(mean(has1) - r1[["pct_c1"]]),
           q_unadj = abs(q_unadj - r1[["q_unadj"]]),
           d_hat = if (nk > 1) abs(dhat - r1[["d_hat_sr08"]]) else 0,
           d_true = if (nu) abs(d_true - r1[["d_true_c2t"]]) else 0)
  if (!all(is.finite(gap)) || any(gap > 1e-8))
    stop("mechanism rebuild differs from cl_rep(): ", paste(names(gap), signif(gap, 3), sep = " = ", collapse = ", "))

  ## The decomposition: q_plug = loc_part + pred_d1 + pred_u + noise_part, exactly.
  pi <- nu / Nt
  ubar_v <- if (nu) mean(v2[iv] - v_loc[skt[tv]]) else 0
  ubar_w <- if (nk) mean(v2[iw] - v_loc[skc[kc]]) else 0
  pred_u <- -pi * (ubar_v - ubar_w)
  loc_part <- sum(yt[tw] - y1w) / Nt
  pred_d1 <- if (nu && nk) pi * s$d1 * (mean(xc[kc]) - mean(xt[tv])) else 0
  noise_part <- if (nu && nk && addv) pi * se_e * (mean(e2[iw]) - mean(ec[kc]) + mean(et[tv]) - mean(e2[iv])) else 0
  ## Curved gap: the same formula with u = dq x^2. Single d: -pi dq (mean x_v^2 - mean x_w^2). sr08_x fits a line in x
  ## to the pair gaps, so only the part of x^2 off its OLS line over the C1:C2 pairs is left (exact twins).
  pred_dq <- if (nu && nk) -pi * dqv * (mean(xt[tv]^2) - mean(xc[kc]^2)) else 0
  pred_dqx <- if (nu && nk > 3) { xw <- xc[kc]; bq <- cov(xw, xw^2) / var(xw); aq <- mean(xw^2) - bq * mean(xw)
    -pi * dqv * mean(xt[tv]^2 - aq - bq * xt[tv]) } else NA_real_
  id_resid <- q_plug - (loc_part + pred_d1 + pred_u + noise_part + pred_dq)

  ## School shares, the treated-school and C2-school parts of pred_u, D and the variances.
  nT_k <- tabulate(skt, K); nu_k <- tabulate(skt[tv], K); pi_k <- nu_k / nT_k
  a_k <- if (nu) nu_k / nu else numeric(K)
  b_k <- if (nk) tabulate(skc[kc], K) / nk else numeric(K)
  pred_pi_unit <- pi * sum((a_k - b_k) * c23_zpi(skt, has1, K))   # share-tied bias per unit sqrt(tau2) * r_pi
  ## C1 reuse (c1_reuse_report.md): SR08's variance plus the covariance 2 n_u s2hat / N_T^2,
  ## s2hat from the d model y ~ x + D on the C1:C2 group (exact twins).
  s2hat_d <- if (nk > 1) sum(lm.fit(cbind(1, c(xc[kc], xc[kc]), rep(0:1, each = nk)), c(y1w, y2w))$residuals^2) /
    (2 * nk - 3) else NA_real_
  se_c <- sqrt(r1[["se_sr08"]]^2 + 2 * nu * s2hat_d / Nt^2)
  J2 <- max(1L, sch2)
  c_j <- if (nu) tabulate(sch2[iv], J2) / nu else numeric(J2)
  e_j <- if (nk) tabulate(sch2[iw], J2) / nk else numeric(J2)
  v2s <- if (has_v) sqrt(s$tau2) * zv2[seq_len(J2)] else numeric(J2)
  pred_u_T <- pi * sum((a_k - b_k) * v_loc)
  pred_u_C2 <- -pi * sum((c_j - e_j) * v2s)
  split_resid <- pred_u - (pred_u_T + pred_u_C2)
  base <- if (nu && nk) 1 / nu + 1 / nk else NA_real_
  S_T <- sum((a_k - b_k)^2); S_C2 <- sum((c_j - e_j)^2)
  var_pi_k <- mean((pi_k - pi)^2)
  D_eq <- if (nu && nk) s$n * var_pi_k / (pi * (1 - pi)) else NA_real_
  covform <- if (nk) sum((pi_k - pi) * v_loc) / (K * (1 - pi)) else NA_real_

  ## Treated-school cluster bootstrap of q_plug: resample schools with their matched sets (their
  ## C1 pairs, their C2-matched units and those units' twins); d-hat is refitted in each draw.
  ksum <- function(x, g) { r <- numeric(K); if (length(x)) { t <- rowsum(x, g); r[as.integer(rownames(t))] <- t[, 1] }; r }
  Sloc_k <- ksum(yt[tw] - y1w, skt[tw]); Sm2_k <- ksum(yt[tv] - y2v, skt[tv])
  P_k <- ksum(y2w - y1w, skt[tw]); np_k <- tabulate(skt[tw], K)
  boot_resid <- (sum(Sloc_k) + sum(Sm2_k) + nu * sum(P_k) / sum(np_k)) / Nt - q_plug   # weights all 1
  idx <- cl_on_stream(st3, function() sample.int(K, K * nboot, replace = TRUE))
  W <- t(apply(matrix(idx, nrow = nboot), 1, tabulate, nbins = K))
  dstar <- drop(W %*% P_k) / drop(W %*% np_k)
  tstar <- (drop(W %*% (Sloc_k + Sm2_k)) + drop(W %*% nu_k) * dstar) / drop(W %*% nT_k)
  ok <- is.finite(tstar)
  se_boot <- if (sum(ok) > 2) sd(tstar[ok]) else NA_real_
  ci <- if (sum(ok) > 2) quantile(tstar[ok], c(.025, .975), names = FALSE) else c(NA_real_, NA_real_)

  c(pi_c2 = pi, n_pairs = nk, n_c2 = nu, q_plug = q_plug, d_hat_exact = dhat,
    ubar_v = ubar_v, ubar_w = ubar_w, pred_u = pred_u, pred_u_T = pred_u_T, pred_u_C2 = pred_u_C2,
    pred_d1 = pred_d1, loc_part = loc_part, noise_part = noise_part,
    S_T = S_T, S_C2 = S_C2, D = S_T / base, D2 = S_C2 / base, D_eq = D_eq, var_pi_k = var_pi_k,
    covform = covform, V_true = pi^2 * s$tau2 * (S_T + S_C2), V_counted = pi^2 * 2 * s$tau2 * base,
    se_boot = se_boot, cover_boot = as.numeric(abs(q_plug) <= 1.96 * se_boot),   # true effect is 0
    cover_boot_pct = as.numeric(ci[1] <= 0 && 0 <= ci[2]), n_boot_bad = sum(!ok),
    pred_pi_unit = pred_pi_unit, s2hat_d = s2hat_d, se_c = se_c, pred_dq = pred_dq, pred_dqx = pred_dqx,
    id_resid = id_resid, split_resid = split_resid, boot_resid = boot_resid, guard_gap = max(gap))
}

## ---- One setting ----------------------------------------------------------------------------------
## Same streams as cl_setting(): the global stream for base_id (so q_sr08 is unchanged), st2 for
## the clustered estimator, and a separate substream st3 for the bootstrap.
c23_setting <- function(id, rng, grid, J = 50, nboot = 200) {
  s <- grid[id, ]; b <- s$base_id; Nc <- s$Nt * s$ratio
  if (s$Nt / s$n > nrow(rng$zb)) stop("too many schools for cl_rng(maxK)")
  if (is.finite(s$M) && s$M > nrow(rng$zv2)) stop("M larger than cl_rng(maxM)")
  assign(".Random.seed", rng$seeds[[b]], envir = globalenv())
  st2 <- new.env(); st2$s <- rng$seeds2[[b]]
  st3 <- new.env(); st3$s <- parallel::nextRNGSubStream(rng$seeds2[[b]])
  it <- seq_len(s$Nt); ic <- seq_len(Nc); i2 <- seq_len(2 * s$Nt); t0 <- proc.time()[["elapsed"]]
  r <- sapply(seq_len(rng$reps), function(k) {
    a <- list(zt = rng$zt[it, k], zc = rng$zc[ic, k], zb = rng$zb[, k], zv = rng$zv[, k],
              zv2 = rng$zv2[, k], u2 = rng$u2[i2, k], et = rng$et[it, k], ec = rng$ec[ic, k],
              e2 = rng$e2[i2, k], s = s)
    if (s$tau2 > 0 && isTRUE(s$r_pi != 0)) {   # tie school k's offset to its C2 share
      mm <- c23_match(a$zt, a$zc, a$zb, s); K <- mm$K
      a$zv[seq_len(K)] <- s$r_pi * c23_zpi(mm$skt, !is.na(mm$m), K) + sqrt(1 - s$r_pi^2) * a$zv[seq_len(K)]
    }
    r1 <- do.call(cl_rep, c(a, list(st2 = st2, J = J)))
    c(r1, do.call(c23_extra, c(a, list(r1 = r1, st3 = st3, nboot = nboot))))
  })
  reps <- data.frame(id = id, base_id = b, cell = s$cell, tau2 = s$tau2, rep = seq_len(ncol(r)),
                     t(r), row.names = NULL)
  list(setting = s, reps = reps, sec = proc.time()[["elapsed"]] - t0)
}

## ---- Runner -----------------------------------------------------------------------------------------
c23_ck <- function(out_dir, id) file.path(out_dir, "reps", sprintf("setting_%05d.rds", id))
c23_source <- function(f) { for (x in f) source(x); invisible(NULL) }
c23_task <- function(id, rng, grid, J, nboot, out_dir) {
  lf <- file.path(out_dir, "logs", paste0("worker_", Sys.getpid(), ".log"))   # one log per process
  res <- tryCatch(c23_setting(id, rng, grid, J, nboot), error = function(e) e)
  if (inherits(res, "error")) { sr08_log(lf, "setting ", id, " ERROR: ", conditionMessage(res)); return(FALSE) }
  f <- c23_ck(out_dir, id); saveRDS(res, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f)
  sr08_log(lf, "setting ", id, " done in ", sprintf("%.1f", res$sec), "s"); TRUE
}
## Top-level, so parLapplyLB sends it without an environment; rng etc. are workers' globals.
c23_task_w <- function(id) c23_task(id, rng, grid, J, nboot, out_dir)

c23_run_par <- function(grid, ids = seq_len(nrow(grid)), out_dir, reps = 2000, J = 50, nboot = 200,
                        seed = 2008, workers = max(1, parallel::detectCores() - 1), maxK = 20) {
  dir.create(file.path(out_dir, "reps"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "logs"), showWarnings = FALSE)
  meta <- list(reps = reps, J = J, nboot = nboot, seed = seed, grid = grid)
  if (maxK != 20) meta$maxK <- maxK                    # the other runs use the default and keep their meta
  mf <- file.path(out_dir, "meta.rds")
  if (file.exists(mf)) { if (!identical(readRDS(mf), meta)) stop(out_dir, " holds a different design; use another out_dir")
  } else saveRDS(meta, mf)
  todo <- ids[!file.exists(c23_ck(out_dir, ids))]
  nw <- min(workers, length(todo)); ml <- file.path(out_dir, "logs", "main.log")
  sr08_log(ml, "start: ", length(ids), " settings, ", length(todo), " to run on ", nw, " workers, reps = ",
           reps, ", J = ", J, ", nboot = ", nboot, ", seed = ", seed)
  if (length(todo)) {
    rng <- cl_rng(seed, reps, maxK = maxK)
    if (nw <= 1) {
      for (id in todo) c23_task(id, rng, grid, J, nboot, out_dir)
    } else {
      cl <- parallel::makeCluster(nw); on.exit(parallel::stopCluster(cl), add = TRUE)
      files <- normalizePath(file.path("R", c("sr08_appendixB.R", "sr08_cluster.R", "mechanism.R")), mustWork = TRUE)
      parallel::clusterCall(cl, c23_source, files)
      parallel::clusterExport(cl, c("rng", "grid", "J", "nboot", "out_dir"), envir = environment())
      parallel::parLapplyLB(cl, todo, c23_task_w, chunk.size = 1)
    }
  }
  done <- ids[file.exists(c23_ck(out_dir, ids))]
  sr08_log(ml, "finished: ", length(done), "/", length(ids), " settings on disk")
  invisible(done)
}

## ---- Exact identities ----------------------------------------------------------------------
c23_stage0 <- function(out_dir = file.path("results", "mechanism", "identities"), reps = 20, J = 5, nboot = 50,
                       seed = 2008) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  g <- c23_grid(tau2 = c(0, .1), rho = c(0, .5), s2t = c(.5, 1.5), icc_x = .2, ratio = c(.5, 2), n = 10,
                M = c(5, Inf))
  rng <- cl_rng(seed, reps)
  res <- lapply(seq_len(nrow(g)), function(id) c23_setting(id, rng, g, J, nboot)$reps)
  ref <- cl_setting(1, rng, g, J)$reps                       # cl_setting() itself, setting 1
  same <- identical(ref$q_sr08, res[[1]]$q_sr08) && identical(ref$se_sr08, res[[1]]$se_sr08) &&
          identical(ref$q_clus, res[[1]]$q_clus)
  R <- do.call(rbind, res)
  pair <- unlist(lapply(unique(g$cell), function(cc) {
    i0 <- which(g$cell == cc & g$tau2 == 0); i1 <- which(g$cell == cc & g$tau2 > 0)
    (res[[i1]]$q_plug - res[[i0]]$q_plug) - res[[i1]]$pred_u }))
  mx <- function(v) max(abs(v), na.rm = TRUE)
  chk <- data.frame(
    check = c("cl_setting() output unchanged (q_sr08, se_sr08, q_clus identical)",
              "rebuild matches cl_rep() (max guard gap)",
              "q_plug = loc + d1 term + pred_u + noise (max residual)",
              "paired: q_plug(tau2) - q_plug(0) = pred_u (max residual)",
              "pred_u = treated-school part + C2-school part (max residual)",
              "bootstrap with all weights 1 returns q_plug (max residual)",
              "D from shares = n Var_k(pi_k) / (pi(1 - pi)) (max gap)",
              "treated-school part = Cov_k(pi_k, v_k) / (1 - pi) (max gap)"),
    value = c(NA, mx(R$guard_gap), mx(R$id_resid), mx(pair), mx(R$split_resid), mx(R$boot_resid),
              mx(R$D_eq - R$D), mx(R$covform - R$pred_u_T)),
    tol = c(NA, 1e-8, 1e-9, 1e-9, 1e-9, 1e-9, 1e-9, 1e-9))
  chk$pass <- c(same, chk$value[-1] <= chk$tol[-1])
  saveRDS(list(grid = g, reps = R, checks = chk), file.path(out_dir, "identities.rds"))
  L <- c("# Mechanism runs: exact identities", "",
         paste0("Written ", format(Sys.time(), "%Y-%m-%d %H:%M"), " by `Rscript R/mechanism.R identities`, ",
                R.version.string, ". seed = ", seed, ", reps = ", reps, ", J = ", J, ", nboot = ", nboot,
                ", ", nrow(g), " settings (tau2 0 and .1, rho 0 and .5, s2t .5 and 1.5, ICC_x .2, ratio .5 and 2, n 10, M 5 and Inf)."), "",
         md_table(transform(chk, value = signif(value, 3))), "",
         if (all(chk$pass)) "**PASS: all identities hold.**" else "**FAIL: see the table.**", "",
         sprintf("Also seen (not checks): mean pi = %.3f, mean deff_T (D) = %.3f, mean deff_C2 (D2) = %.3f, bootstrap draws with no pairs = %d.",
                 mean(R$pi_c2), mean(R$D, na.rm = TRUE), mean(R$D2, na.rm = TRUE), sum(R$n_boot_bad)))
  writeLines(L, file.path(out_dir, "identities.md"))
  print(chk, row.names = FALSE)
  invisible(chk)
}

## ---- Report: predictions first, then observed ----------------------------------------------------------
## Pass 1 writes predictions.csv using only the tau2 = 0 outcomes and, from tau2 > 0 settings, the
## SR08 SEs and the formula terms; it never reads a tau2 > 0 estimate or any coverage indicator.
## Pass 2 then computes the observed results and the pass flags.
c23_report <- function(out_dir, z = 1.96) {
  meta <- readRDS(file.path(out_dir, "meta.rds")); g <- meta$grid
  have <- file.exists(c23_ck(out_dir, seq_len(nrow(g))))
  rd <- function(id) readRDS(c23_ck(out_dir, id))$reps
  key <- if (!is.null(g$pair)) g$pair else g$cell          # tau1_c2share: one tau2 = 0 row per pair
  rpi <- if (!is.null(g$r_pi)) g$r_pi else rep(0, nrow(g))
  pairs <- do.call(rbind, lapply(unique(g$cell), function(cc) {
    i1 <- which(g$cell == cc & g$tau2 > 0 & have); if (!length(i1)) return(NULL)
    i0 <- which(key == key[i1[1]] & g$tau2 == 0)
    if (length(i0) != 1 || !have[i0]) return(NULL)
    data.frame(i0 = i0, i1 = i1) }))
  if (is.null(pairs)) stop("no complete tau2 pairs in ", out_dir)

  P <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(p) {
    R0 <- rd(pairs$i0[p]); R1 <- rd(pairs$i1[p]); s <- g[pairs$i1[p], ]; rp <- rpi[pairs$i1[p]]
    stopifnot(identical(R0$rep, R1$rep))
    b_pred <- mean(R0$q_sr08) + mean(R1$pred_u)
    sd_pred <- sqrt(var(R0$q_sr08) + mean(R1$V_true))
    data.frame(id = pairs$i1[p], cell = s$cell, tau2 = s$tau2, rho = s$rho, r_pi = rp, s2t = s$s2t, icc_x = s$icc_x,
               ratio = s$ratio, n = s$n, M = s$M, pi = mean(R1$pi_c2),
               deff_T = mean(R1$D, na.rm = TRUE), deff_C2 = mean(R1$D2, na.rm = TRUE),
               deff_u = mean((R1$D + R1$D2) / 2, na.rm = TRUE),
               sign_pred = if (rp != 0) sign(rp) else if (s$rho == 0 || s$icc_x == 0 || s$s2t == 1) 0 else sign(s$s2t - 1),
               dq_pred_pi = if (rp != 0) sqrt(s$tau2) * rp * mean(R0$pred_pi_unit) else NA_real_,   # tau2 = 0 shares only
               b_pred = b_pred, sd_pred = sd_pred,
               cover_pred_sr08 = mean(pnorm((z * R1$se_sr08 - b_pred) / sd_pred) -
                                      pnorm((-z * R1$se_sr08 - b_pred) / sd_pred)))
  }))
  write.csv(P, file.path(out_dir, "predictions.csv"), row.names = FALSE)
  writeLines(c("# Mechanism runs: predictions", "",
               paste0("Written ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " for ", nrow(P),
                      " tau2 > 0 settings, without using any tau2 > 0 estimate or coverage indicator."),
               "", "Columns: `predictions.csv`. sign_pred is the sign of the bias the mechanism predicts (rho > 0,",
               "ICC_x > 0: negative at s2t = .5, positive at 1.5, zero at 1); deff_u = (deff_T + deff_C2)/2 is the",
               "true / counted ratio of the school-offset variance (deff_u was ratio_pred, deff_T was D, deff_C2 was D2);",
               "cover_pred_sr08 uses V_true and the tau2 = 0 cell.",
               "For rho > 0 the variance part of cover_pred_sr08 assumes the offsets are independent of the",
               "matches, which they are not; its bias part (b_pred) does not need that assumption.",
               "Rows with offsets tied to the C2 share (r_pi > 0): sign_pred = sign(r_pi); dq_pred_pi = sqrt(tau2) r_pi E[pi sum_k (a_k - b_k) z_k],",
               "from the tau2 = 0 row's school shares only; the same independence caveat applies to cover_pred_sr08."),
             file.path(out_dir, "predictions.md"))

  O <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(p) {
    R0 <- rd(pairs$i0[p]); R1 <- rd(pairs$i1[p]); Rn <- nrow(R1)
    dq <- R1$q_sr08 - R0$q_sr08; dqp <- R1$q_plug - R0$q_plug
    vr <- var(dqp) / mean(R1$V_true); cov1 <- mean(abs(R1$q_sr08) <= z * R1$se_sr08)
    mx <- function(v) max(abs(v), na.rm = TRUE)
    data.frame(id = pairs$i1[p], bias_dq = mean(dq), mcse_dq = sd(dq) / sqrt(Rn), mean_pred_u = mean(R1$pred_u),
               rse0_sr08 = sqrt(mean(R0$se_sr08^2)) / sd(R0$q_sr08), rse_sr08 = sqrt(mean(R1$se_sr08^2)) / sd(R1$q_sr08),
               var_ratio = vr, mcse_var_ratio = vr * sqrt(2 / (Rn - 1)),
               cover0_sr08 = mean(abs(R0$q_sr08) <= z * R0$se_sr08), cover_sr08 = cov1,
               mcse_cover = sqrt(cov1 * (1 - cov1) / Rn),
               cover_clus = mean(abs(R1$q_clus) <= z * R1$se_clus, na.rm = TRUE),
               cover_boot = mean(R1$cover_boot, na.rm = TRUE), cover_boot_pct = mean(R1$cover_boot_pct, na.rm = TRUE),
               cover0_c = if (is.null(R0$se_c)) NA_real_ else mean(abs(R0$q_sr08) <= z * R0$se_c, na.rm = TRUE),
               cover_c = if (is.null(R1$se_c)) NA_real_ else mean(abs(R1$q_sr08) <= z * R1$se_c, na.rm = TRUE),
               id_resid_max = mx(c(R0$id_resid, R1$id_resid)), pair_resid_max = mx(dqp - R1$pred_u),
               split_resid_max = mx(R1$split_resid), boot_resid_max = mx(c(R0$boot_resid, R1$boot_resid)),
               guard_max = mx(c(R0$guard_gap, R1$guard_gap)), deff_T_eq_gap = mx(R1$D_eq - R1$D),
               covform_gap = mx(R1$covform - R1$pred_u_T))
  }))
  X <- merge(P, O, by = "id")
  X$p1_identities <- with(X, id_resid_max < 1e-9 & pair_resid_max < 1e-9 & split_resid_max < 1e-9 &
                            boot_resid_max < 1e-9 & guard_max < 1e-8 & deff_T_eq_gap < 1e-9 & covform_gap < 1e-9)
  X$p2_bias <- with(X, ifelse(sign_pred == 0, abs(bias_dq) <= 2 * mcse_dq,
                              sign(bias_dq) == sign_pred & abs(bias_dq) > 2 * mcse_dq))
  X$p2b_pi <- with(X, ifelse(r_pi != 0, abs(bias_dq - dq_pred_pi) <= 2 * mcse_dq, NA))
  X$p3_variance <- with(X, ifelse(rho == 0 & r_pi == 0, abs(var_ratio - 1) <= 2 * mcse_var_ratio, NA))
  X$p4_coverage <- with(X, abs(cover_sr08 - cover_pred_sr08) <= 2 * mcse_cover)
  write.csv(X, file.path(out_dir, "results.csv"), row.names = FALSE)
  byr <- if (any(X$r_pi != 0)) "r_pi" else NULL             # tables of the offsets run stay as they were

  agg <- function(d, by, f) {
    a <- aggregate(d[f], d[by], function(v) mean(v, na.rm = TRUE))
    a$cells <- aggregate(d[f[1]], d[by], length)[[length(by) + 1]]; a }
  r3 <- function(d) { d[] <- lapply(d, function(v) if (is.numeric(v)) signif(v, 3) else v); d }
  X$deff_bin <- cut(X$deff_u, c(-Inf, .9, 1.1, Inf), labels = c("< 0.9", "0.9-1.1", "> 1.1"))
  L <- c(paste0("# Mechanism run: ", sub("_", " ", basename(out_dir)), ", report"), "",
         paste0("Written ", format(Sys.time(), "%Y-%m-%d %H:%M"), " from `", out_dir, "` (reps = ", meta$reps,
                ", J = ", meta$J, ", nboot = ", meta$nboot, ", seed = ", meta$seed, "). Predictions were written first: ",
                "see `predictions.md`. All rows: `results.csv`."), "",
         paste0("deff_T and deff_C2 are the ",
                "design effects of the school-offset term for treated and C2 schools (they were D and D2), and ",
                "deff_u = (deff_T + deff_C2)/2 is its true / counted variance ratio (was ratio_pred). deff_bin was D_bin, ",
                "and deff_T_eq_gap was D_eq_gap. rse0_sr08 and rse_sr08 are r_SE = RMS ModSE / EmpSE of SR08 at tau2 = 0 ",
                "and at tau2 > 0 (new columns). The per-replication files keep the old names D, D2 and D_eq."), "",
         "## 1. Exact identities", "",
         sprintf("All %d tau2 > 0 settings pass: %s. Largest residuals: decomposition %.1e, paired %.1e, split %.1e, bootstrap %.1e, guard %.1e, deff_T %.1e, Cov form %.1e.",
                 nrow(X), all(X$p1_identities), max(X$id_resid_max), max(X$pair_resid_max), max(X$split_resid_max),
                 max(X$boot_resid_max), max(X$guard_max), max(X$deff_T_eq_gap), max(X$covform_gap)), "",
         "## 2. Bias of q(tau2) - q(0), by rho x ICC_x x s2t", "",
         md_table(r3(agg(X, c(byr, "rho", "icc_x", "s2t", "tau2"), c("bias_dq", "mcse_dq", "sign_pred", "p2_bias")))), "",
         "## 3. Variance ratio var(q_plug(tau2) - q_plug(0)) / mean(V_true), rho = 0", "",
         md_table(r3(agg(X[X$rho == 0 & X$r_pi == 0, ], c("M", "n", "ratio", "tau2"), c("var_ratio", "mcse_var_ratio", "p3_variance")))), "",
         "## 4. Coverage by rho x deff_u = (deff_T + deff_C2)/2 (for rho > 0 the prediction's variance part assumes independence)", "",
         md_table(r3(agg(X, c(byr, "rho", "deff_bin", "tau2"), c("deff_u", "pi", "cover0_sr08", "cover_sr08", "cover_pred_sr08",
                                                  "cover_boot", "cover_boot_pct", "cover_clus", "p4_coverage")))), "",
         sprintf("Pass shares: bias %.2f, variance %.2f (rho = 0), coverage vs prediction %.2f.",
                 mean(X$p2_bias), mean(X$p3_variance, na.rm = TRUE), mean(X$p4_coverage)))
  if (!is.null(byr)) L <- c(L, "",
         "## 5. Bias of q(tau2) - q(0) when the offset is tied to the C2 share (r_pi > 0)", "",
         md_table(r3(agg(X[X$r_pi != 0, ], c("icc_x", "s2t", "n", "tau2"), c("pi", "bias_dq", "dq_pred_pi", "mcse_dq", "p2_bias", "p2b_pi",
                                                                     "cover0_sr08", "cover_sr08", "cover_boot")))), "",
         sprintf("Pass shares, offsets tied to the C2 share: sign %.2f, closed-form bias within 2 MCSE %.2f.",
                 mean(X$p2_bias[X$r_pi != 0]), mean(X$p2b_pi, na.rm = TRUE)))
  if (any(is.finite(X$cover_c))) L <- c(L, "",
         "## 6. C1-reuse correction: coverage with se_c = sqrt(T + 2 n_u s2hat / N_T^2)", "",
         md_table(r3(agg(X, c(byr, "rho", "deff_bin", "tau2"), c("cover0_sr08", "cover0_c", "cover_sr08", "cover_c", "cover_boot")))))
  if (length(unique(X$n)) > 2 || any(X$ratio >= 5)) L <- c(L, "",   # school_size only
         "## 7. By C1/T ratio and school size n", "",
         sprintf("Treated schools per run (Nt = %d): %s.", g$Nt[1],
                 paste0("K = ", g$Nt[1] / sort(unique(X$n)), " at n = ", sort(unique(X$n)), collapse = ", ")), "",
         md_table(r3(agg(X, c("tau2", "ratio", "n"), c("pi", "deff_T", "deff_u", "rse0_sr08", "rse_sr08", "cover0_sr08", "cover_sr08",
                                                     "cover_pred_sr08", "p4_coverage", "cover_boot", "cover_c", "cover_clus")))), "",
         "## 8. ICC_x x n at tau2 = 1", "",
         md_table(r3(agg(X[X$tau2 == max(X$tau2), ], c("icc_x", "n"), c("pi", "deff_T", "deff_u", "var_ratio", "cover_sr08",
                                                                       "cover_pred_sr08", "cover_boot", "cover_c")))))
  ref <- file.path(dirname(out_dir), "offsets")
  same <- function(m1) identical(m1[c("reps", "J", "nboot", "seed", "maxK")], meta[c("reps", "J", "nboot", "seed", "maxK")])
  if (!is.null(g$pair) && file.exists(file.path(ref, "meta.rds")) && same(readRDS(file.path(ref, "meta.rds")))) {
    g1 <- readRDS(file.path(ref, "meta.rds"))$grid                   # tau2 = 0 rows must reproduce the offsets run
    dif <- vapply(which(g$tau2 == 0 & have), function(i) {
      j <- which(g1$tau2 == 0 & g1$rho == 0 & paste(g1$s2t, g1$icc_x, g1$ratio, g1$n, g1$M, sep = "|") == g$pair[i])
      if (length(j) != 1 || !file.exists(c23_ck(ref, j))) return(NA_real_)
      a <- rd(i); b <- readRDS(c23_ck(ref, j))$reps; v <- c("q_sr08", "se_sr08", "q_clus", "q_plug", "se_boot")
      max(abs(as.matrix(a[v]) - as.matrix(b[v])), na.rm = TRUE) }, 0)
    L <- c(L, "", sprintf("Reproduction: the %d tau2 = 0 rows match the offsets run to %.1e (q_sr08, se_sr08, q_clus, q_plug, se_boot).",
                          sum(is.finite(dif)), max(dif, na.rm = TRUE)))
  }
  writeLines(L, file.path(out_dir, "report.md"))
  invisible(X)
}

## ---- Curved-gap report: a gap that is not linear in x ----
## Pairs each dq > 0 row with its dq = 0, tau2 = 0 baseline. Pass 1 (predictions.csv) uses the baseline's
## estimates and, from the dq row, only the formula terms (X and matches) and the SEs. True effect = 0.
c23_report3 <- function(out_dir, z = 1.96) {
  meta <- readRDS(file.path(out_dir, "meta.rds")); g <- meta$grid
  have <- file.exists(c23_ck(out_dir, seq_len(nrow(g))))
  rd <- function(id) readRDS(c23_ck(out_dir, id))$reps
  pairs <- do.call(rbind, lapply(which(g$dq > 0 & have), function(i1) {
    i0 <- which(g$pair == g$pair[i1] & g$dq == 0 & g$tau2 == 0)
    if (length(i0) == 1 && have[i0]) data.frame(i0 = i0, i1 = i1) }))
  if (is.null(pairs)) stop("no complete dq pairs in ", out_dir)
  cv <- function(q, se) mean(abs(q) <= z * se, na.rm = TRUE)
  cpred <- function(a, se) { b <- mean(a, na.rm = TRUE); s <- sd(a, na.rm = TRUE)
    mean(pnorm((z * se - b) / s) - pnorm((-z * se - b) / s), na.rm = TRUE) }
  P <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(p) {
    R0 <- rd(pairs$i0[p]); R1 <- rd(pairs$i1[p]); s <- g[pairs$i1[p], ]
    stopifnot(identical(R0$rep, R1$rep))
    a <- R0$q_sr08 + R1$pred_dq + R1$pred_u; ax <- R0$q_sr08x + R1$pred_dqx
    data.frame(id = pairs$i1[p], tau2 = s$tau2, dq = s$dq, s2t = s$s2t, icc_x = s$icc_x, ratio = s$ratio, n = s$n,
               M = s$M, pi = mean(R1$pi_c2), pred_sr08 = mean(R1$pred_dq + R1$pred_u),
               pred_sr08x = if (s$tau2 == 0) mean(R1$pred_dqx, na.rm = TRUE) else NA_real_,
               cover_pred_sr08 = cpred(a, R1$se_sr08),
               cover_pred_sr08x = if (s$tau2 == 0) cpred(ax, R1$se_sr08x) else NA_real_)
  }))
  write.csv(P, file.path(out_dir, "predictions.csv"), row.names = FALSE)
  writeLines(c("# Curved gap: predictions", "",
               paste0("Written ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " for ", nrow(P),
                      " dq > 0 settings, without using any dq > 0 estimate or coverage indicator."), "",
               "pred_sr08 = mean of -pi dq (mean x_v^2 - mean x_w^2) + pred_u (exact for the plug-in, paired with dq = 0, tau2 = 0).",
               "pred_sr08x = mean of -pi dq mean_v(x^2 - L(x)), L = the OLS line of x^2 on x over the C1:C2 pairs (tau2 = 0 rows).",
               "cover_pred_* = coverage of the dq row's SEs if the estimate were the baseline estimate plus that term."),
             file.path(out_dir, "predictions.md"))

  est <- c("sr08", "sr08x", "clus", "clusx", "unadj", "local")
  O <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(p) {
    R0 <- rd(pairs$i0[p]); R1 <- rd(pairs$i1[p]); Rn <- nrow(R1)
    pb <- sapply(est, function(e) { d <- R1[[paste0("q_", e)]] - R0[[paste0("q_", e)]]
      c(mean(d, na.rm = TRUE), sd(d, na.rm = TRUE) / sqrt(sum(is.finite(d)))) })
    mx <- function(v) max(abs(v), na.rm = TRUE)
    c1 <- cv(R1$q_sr08, R1$se_sr08); c1x <- cv(R1$q_sr08x, R1$se_sr08x)
    data.frame(id = pairs$i1[p], as.list(setNames(pb[1, ], paste0("pbias_", est))),
               as.list(setNames(pb[2, ], paste0("mcse_", est))),
               as.list(setNames(sapply(est, function(e) mean(R1[[paste0("q_", e)]], na.rm = TRUE)), paste0("bias_", est))),
               as.list(setNames(sapply(est, function(e) sqrt(mean(R1[[paste0("q_", e)]]^2, na.rm = TRUE))), paste0("rmse_", est))),
               cover0_sr08 = cv(R0$q_sr08, R0$se_sr08), cover0_sr08x = cv(R0$q_sr08x, R0$se_sr08x),
               cover_sr08 = c1, mcse_cover_sr08 = sqrt(c1 * (1 - c1) / Rn),
               cover_sr08x = c1x, mcse_cover_sr08x = sqrt(c1x * (1 - c1x) / Rn),
               cover_clus = cv(R1$q_clus, R1$se_clus), cover_clusx = cv(R1$q_clusx, R1$se_clusx),
               cover_boot = mean(R1$cover_boot, na.rm = TRUE), cover_c = cv(R1$q_sr08, R1$se_c),
               n_sr08x_na = sum(is.na(R1$q_sr08x)), n_clusx_fallback = sum(R1$clusx_fallback, na.rm = TRUE),
               id_resid_max = mx(c(R0$id_resid, R1$id_resid)),
               pair_resid_max = mx(R1$q_plug - R0$q_plug - R1$pred_dq - R1$pred_u),
               boot_resid_max = mx(c(R0$boot_resid, R1$boot_resid)), guard_max = mx(c(R0$guard_gap, R1$guard_gap)))
  }))
  X <- merge(P, O, by = "id")
  X$p1_identities <- with(X, id_resid_max < 1e-9 & pair_resid_max < 1e-9 & boot_resid_max < 1e-9 & guard_max < 1e-8)
  X$p2_sr08 <- with(X, abs(pbias_sr08 - pred_sr08) <= 2 * mcse_sr08)
  X$p2_sr08x <- with(X, ifelse(tau2 == 0, abs(pbias_sr08x - pred_sr08x) <= 2 * mcse_sr08x, NA))
  X$p2_smaller <- with(X, abs(pbias_sr08x) < abs(pbias_sr08))
  X$p4_sr08 <- with(X, abs(cover_sr08 - cover_pred_sr08) <= 2 * mcse_cover_sr08)
  X$p4_sr08x <- with(X, ifelse(tau2 == 0, abs(cover_sr08x - cover_pred_sr08x) <= 2 * mcse_cover_sr08x, NA))
  write.csv(X, file.path(out_dir, "results.csv"), row.names = FALSE)

  agg <- function(d, by, f) {
    a <- aggregate(d[f], d[by], function(v) mean(v, na.rm = TRUE))
    a$cells <- aggregate(d[f[1]], d[by], length)[[length(by) + 1]]; a }
  r3 <- function(d) { d[] <- lapply(d, function(v) if (is.numeric(v)) signif(v, 3) else v); d }
  L <- c("# Curved gap (not linear in x): report", "",
         paste0("Written ", format(Sys.time(), "%Y-%m-%d %H:%M"), " from `", out_dir, "` (reps = ", meta$reps,
                ", J = ", meta$J, ", nboot = ", meta$nboot, ", seed = ", meta$seed, "). Predictions were written first: ",
                "see `predictions.md` and `predictions_prior.md`. All rows: `results.csv`. True effect = 0, so bias_* = mean q."), "",
         "## 1. Exact identities", "",
         sprintf("All %d dq > 0 settings pass: %s. Largest residuals: decomposition %.1e, paired %.1e, bootstrap %.1e, guard %.1e.",
                 nrow(X), all(X$p1_identities), max(X$id_resid_max), max(X$pair_resid_max), max(X$boot_resid_max),
                 max(X$guard_max)), "",
         "## 2. Paired bias q(dq) - q(0) against the closed forms, by tau2 x dq x s2t", "",
         md_table(r3(agg(X, c("tau2", "dq", "s2t"), c("pi", "pred_sr08", "pbias_sr08", "pred_sr08x", "pbias_sr08x",
                                                      "pbias_clus", "pbias_clusx", "pbias_unadj", "pbias_local")))), "",
         sprintf("Pass shares: sr08 within 2 MCSE of its closed form %.2f; sr08_x within 2 MCSE of its closed form %.2f (tau2 = 0); |sr08_x| < |sr08| %.2f.",
                 mean(X$p2_sr08), mean(X$p2_sr08x, na.rm = TRUE), mean(X$p2_smaller)), "",
         "## 3. Paired bias at dq = .25, tau2 = 0, by ratio x n x ICC_x", "",
         md_table(r3(agg(X[X$dq == .25 & X$tau2 == 0, ], c("ratio", "n", "icc_x"),
                         c("pi", "pbias_sr08", "pbias_sr08x", "pbias_clus", "pbias_clusx", "mcse_sr08")))), "",
         "## 4. Coverage, by tau2 x dq x s2t", "",
         md_table(r3(agg(X, c("tau2", "dq", "s2t"), c("cover0_sr08", "cover_sr08", "cover_pred_sr08", "cover0_sr08x", "cover_sr08x",
                                                      "cover_pred_sr08x", "cover_clus", "cover_clusx", "cover_boot", "cover_c")))), "",
         sprintf("Pass shares: sr08 coverage within 2 MCSE of prediction %.2f; sr08_x %.2f (tau2 = 0).",
                 mean(X$p4_sr08), mean(X$p4_sr08x, na.rm = TRUE)), "",
         "## 5. RMSE, by tau2 x dq", "",
         md_table(r3(agg(X, c("tau2", "dq"), paste0("rmse_", est)))), "",
         sprintf("sr08_x NA replications: %d; clus_x fallbacks to sr08_x: %d (all settings).",
                 sum(X$n_sr08x_na), sum(X$n_clusx_fallback)))
  ref <- file.path(dirname(out_dir), "tau1_c2share")
  if (file.exists(file.path(ref, "meta.rds"))) {
    m2 <- readRDS(file.path(ref, "meta.rds"))
    if (identical(m2[c("reps", "J", "nboot", "seed", "maxK")], meta[c("reps", "J", "nboot", "seed", "maxK")])) {
      g2 <- m2$grid                                                 # dq = 0 rows must reproduce tau1_c2share
      dif <- vapply(which(g$dq == 0 & have), function(i) {
        j <- which(g2$tau2 == 0 & g2$pair == g$pair[i])
        if (length(j) != 1 || !file.exists(c23_ck(ref, j))) return(NA_real_)
        a <- rd(i); b <- readRDS(c23_ck(ref, j))$reps; v <- c("q_sr08", "se_sr08", "q_clus", "q_sr08x", "q_clusx", "q_plug", "se_boot")
        max(abs(as.matrix(a[v]) - as.matrix(b[v])), na.rm = TRUE) }, 0)
      L <- c(L, "", sprintf("Reproduction: the %d dq = 0 rows match the tau2 = 0 rows of tau1_c2share to %.1e (%s).",
                            sum(is.finite(dif)), max(dif, na.rm = TRUE), "q_sr08, se_sr08, q_clus, q_sr08x, q_clusx, q_plug, se_boot"))
    }
  }
  writeLines(L, file.path(out_dir, "report.md"))
  invisible(X)
}

if (sys.nframe() == 0) {
  args <- commandArgs(TRUE); mode <- if (length(args)) args[1] else "identities"
  out <- file.path("results", "mechanism")
  if (mode == "identities") {
    c23_stage0()
  } else if (mode == "smoke") {
    g <- c23_grid()
    cells <- c("0.5|0.5|0.2|1|10|Inf", "0.5|1.5|0.2|1|10|Inf", "0|1.5|0.2|0.5|10|5", "0|1|0|2|20|Inf")
    ids <- which(g$cell %in% cells); stopifnot(length(ids) == 12)
    c23_run_par(g, ids, file.path(out, "smoke"), reps = 50, J = 5, nboot = 50, workers = 4)
    print(c23_report(file.path(out, "smoke"))[, c("cell", "tau2", "pi", "deff_u", "bias_dq", "mcse_dq",
                                                   "var_ratio", "cover_sr08", "cover_pred_sr08", "cover_boot", "p1_identities")])
  } else if (mode == "offsets") {
    done <- c23_run_par(c23_grid(), out_dir = file.path(out, "offsets"))
    cat(length(done), "settings on disk in results/mechanism/offsets\n")
  } else if (mode == "smoke2") {
    g <- c23_grid2(); ids <- which(g$pair %in% c("1.5|0.2|1|10|Inf", "1|0|2|20|5")); stopifnot(length(ids) == 9)
    c23_run_par(g, ids, file.path(out, "smoke2"), reps = 50, J = 5, nboot = 50, workers = 2)
    print(c23_report(file.path(out, "smoke2"))[, c("cell", "tau2", "pi", "bias_dq", "dq_pred_pi", "mcse_dq",
                                                    "cover_sr08", "cover_c", "p1_identities")])
  } else if (mode == "tau1_c2share") {
    w <- if (length(args) > 1) as.integer(args[2]) else 4L
    done <- c23_run_par(c23_grid2(), out_dir = file.path(out, "tau1_c2share"), workers = w)
    cat(length(done), "settings on disk in results/mechanism/tau1_c2share\n")
  } else if (mode == "smoke3") {
    g <- c23_grid3(); ids <- which(g$pair %in% c("1.5|0.2|1|10|Inf", "0.5|0|0.5|20|5")); stopifnot(length(ids) == 8)
    c23_run_par(g, ids, file.path(out, "smoke3"), reps = 50, J = 5, nboot = 50, workers = 2)
    print(c23_report3(file.path(out, "smoke3"))[, c("tau2", "dq", "s2t", "pi", "pred_sr08", "pbias_sr08", "pred_sr08x",
                                                     "pbias_sr08x", "pbias_clusx", "cover_sr08", "cover_sr08x", "p1_identities")])
  } else if (mode == "curved_gap") {
    w <- if (length(args) > 1) as.integer(args[2]) else 4L
    done <- c23_run_par(c23_grid3(), out_dir = file.path(out, "curved_gap"), workers = w)
    cat(length(done), "settings on disk in results/mechanism/curved_gap\n")
  } else if (mode == "report3") {
    c23_report3(file.path(out, if (length(args) > 1) args[2] else "curved_gap"))
  } else if (mode == "smoke4") {
    g <- c23_grid4(); ids <- which(g$cell %in% c("0|1.5|0.2|0.5|6|Inf", "0|1|0|5|30|5")); stopifnot(length(ids) == 6)
    c23_run_par(g, ids, file.path(out, "smoke4"), reps = 50, J = 5, nboot = 50, workers = 2, maxK = 30)
    print(c23_report(file.path(out, "smoke4"))[, c("cell", "tau2", "pi", "deff_T", "deff_u", "var_ratio", "cover_sr08",
                                                    "cover_pred_sr08", "cover_boot", "p1_identities")])
  } else if (mode == "school_size") {
    w <- if (length(args) > 1) as.integer(args[2]) else 4L
    done <- c23_run_par(c23_grid4(), out_dir = file.path(out, "school_size"), workers = w, maxK = 30)
    cat(length(done), "settings on disk in results/mechanism/school_size\n")
  } else if (mode == "report") {
    c23_report(file.path(out, if (length(args) > 1) args[2] else "offsets"))
  } else stop("usage: Rscript R/mechanism.R [identities|smoke|offsets|smoke2|tau1_c2share [w]|smoke3|curved_gap [w]|report3 [dir]|",
              "smoke4|school_size [w]|report [dir]]")
}
