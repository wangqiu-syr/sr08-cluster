# sr08_cluster.R
# Clustered extension of the SR08 Appendix B rebuild (R/sr08_appendixB.R, sr08-replication v1.1.0).
# This file calls the rebuild; it does not edit it.
# Notation: T (treated), C1 (local controls, same school), C2 (non-local controls), school k.
# Author: Qiu Wang. License: MIT.
#
# Usage (from the repo root):  Rscript R/sr08_cluster.R s1
#   s1 = check that the extension with tau2 = 0, ICC_x = 0, sig2_e = 0, C2 infinite and pooled
#        matching reproduces sr08_rep() per replication, on base settings 1, 101 and 1500.

if (!exists("sr08_rep")) source(file.path("R", "sr08_appendixB.R"))

## Cluster factors (defaults = SR08). n = students per treated school; local C1 school has
## ratio * n students; M = number of non-local C2 schools (Inf = a new school for every twin);
## icc_x = ICC of X; tau2 = variance of school offsets on Y; sig2_e = student noise on Y;
## rho = corr(school X effect, school Y offset); within = match T to C1 inside each school.
## r2 = R^2(Y | X) among C1 controls; NA = no student noise (SR08). With r2 set, sig2_e is derived from it
## and a0 = "linear" (Y = X at a = 0), so a = 0 still has an X signal.
## dq = optional nonlinear group difference: C2 outcomes get + dq * x^2 (0 = SR08's linear d0 + d1 x).
cl_factors <- function(n = 10, M = Inf, icc_x = 0, tau2 = 0, sig2_e = 0, rho = 0, within = FALSE, r2 = NA_real_, dq = 0)
  data.frame(n = n, M = M, icc_x = icc_x, tau2 = tau2, sig2_e = sig2_e, rho = rho, within = within, r2 = r2, dq = dq)

cl_grid <- function(base_ids = seq_len(nrow(sr08_grid())), f = cl_factors()) {
  b <- sr08_grid()[base_ids, , drop = FALSE]; b$base_id <- base_ids
  g <- cbind(b[rep(seq_len(nrow(b)), each = nrow(f)), , drop = FALSE],
             f[rep(seq_len(nrow(f)), times = nrow(b)), , drop = FALSE])
  rownames(g) <- NULL; g
}

## The rebuild's draws and streams, unchanged, plus new draws from a separate seed (seed + 3) and a
## second stream per base setting (next substream) for the clustered estimator's imputations.
cl_rng <- function(seed = 2008, reps = 500, maxK = 20, maxM = 50) {
  r <- sr08_rng(seed, reps)
  r$seeds2 <- lapply(r$seeds, parallel::nextRNGSubStream)
  set.seed(seed + 3)                                   # L'Ecuyer-CMRG (set by sr08_rng)
  maxNt <- nrow(r$zt); maxNc <- nrow(r$zc); n2 <- max(maxM, 2 * maxNt)
  r$zb  <- matrix(rnorm(maxK * reps), maxK)            # school effect on X (T_k and C1_k share it)
  r$zv  <- matrix(rnorm(maxK * reps), maxK)            # local school offset on Y
  r$zv2 <- matrix(rnorm(n2 * reps), n2)                # non-local offsets (per school, or per twin if M = Inf)
  r$u2  <- matrix(runif(2 * maxNt * reps), 2 * maxNt)  # which non-local school each C2 twin comes from
  r$et  <- matrix(rnorm(maxNt * reps), maxNt)          # student noise on Y: T
  r$ec  <- matrix(rnorm(maxNc * reps), maxNc)          #                     C1
  r$e2  <- matrix(rnorm(2 * maxNt * reps), 2 * maxNt)  #                     C2 twins
  r
}

## Run f() on stream env$s (saved back), leaving the global stream untouched.
cl_on_stream <- function(env, f) {
  g <- get(".Random.seed", envir = globalenv())
  assign(".Random.seed", env$s, envir = globalenv())
  on.exit({ env$s <- get(".Random.seed", envir = globalenv()); assign(".Random.seed", g, envir = globalenv()) })
  f()
}

## Student noise from R^2(Y | X) among C1 controls, X ~ N(-B/2, 2 - s2t), with a0 = "linear":
## Var f(X) = Var(exp(aX)) (closed form), or Var(X) at a = 0; plus Var((d0 + d1 X) D) = 0 for C1.
cl_sig2e <- function(s) {
  mu <- -s$B / 2; v <- 2 - s$s2t
  vf <- if (s$a == 0) v else exp(2 * s$a * mu + s$a^2 * v) * (exp(s$a^2 * v) - 1)
  vf * (1 - s$r2) / s$r2
}

## One replication. Estimator 1 (SR08 single d) repeats sr08_rep() step by step and uses the
## global stream exactly as the rebuild does; everything else uses pre-drawn values or stream st2.
cl_rep <- function(zt, zc, zb, zv, zv2, u2, et, ec, e2, s, st2, J = 50, caliper_sd = 0.2, a0 = "stuart", st3 = NULL) {
  Nt <- length(zt); Nc <- length(zc)
  if (!is.null(s$r2) && !is.na(s$r2)) { a0 <- "linear"; s$sig2_e <- cl_sig2e(s) }
  skt <- ceiling(seq_len(Nt) / s$n); skc <- ceiling(seq_len(Nc) / (s$ratio * s$n))   # schools
  K <- max(skt)
  if (s$icc_x > 0) {
    zt <- sqrt(1 - s$icc_x) * zt + sqrt(s$icc_x) * zb[skt]
    zc <- sqrt(1 - s$icc_x) * zc + sqrt(s$icc_x) * zb[skc]
  }
  xt <- s$B / 2 + sqrt(s$s2t) * zt; xc <- -s$B / 2 + sqrt(2 - s$s2t) * zc
  my <- function(x, D) mu_y(x, s$a, s$d0, s$d1, D = D, a0 = a0)
  has_v <- s$tau2 > 0; addv <- has_v || s$sig2_e > 0; se_e <- sqrt(s$sig2_e)
  v_loc <- if (has_v) sqrt(s$tau2) * (s$rho * zb[seq_len(K)] + sqrt(1 - s$rho^2) * zv[seq_len(K)]) else rep(0, K)
  yt <- my(xt, 0); yc1 <- my(xc, 0)
  if (addv) { yt <- yt + v_loc[skt] + se_e * et; yc1 <- yc1 + v_loc[skc] + se_e * ec }
  iisb <- if (s$a == 0 && a0 == "stuart") (mean(xt) - mean(xc))^2 else (mean(yt) - mean(yc1))^2

  cal <- caliper_sd * sd(xt)                                # Step 1: C1:T, caliper inside the loop
  if (isTRUE(s$within)) {
    m <- rep(NA_integer_, Nt)
    for (k in seq_len(K)) { it <- which(skt == k); ic <- which(skc == k)
      if (length(ic)) m[it] <- ic[greedy_caliper(xt[it], xc[ic], cal)] }
  } else m <- greedy_caliper(xt, xc, cal)
  has1 <- !is.na(m); kc <- m[has1]; nk <- length(kc); nu <- sum(!has1)

  x12 <- c(xc[kc], xc[kc]); D12 <- rep(0:1, each = length(kc))   # Step 2: C1:C2 exact twins
  y12 <- my(x12, D12)
  y2t <- my(xt[!has1], 1)                                         # Step 3: C2:T exact twins
  sch2 <- if (is.finite(s$M)) ceiling(u2[seq_len(nk + nu)] * s$M) else seq_len(nk + nu)
  v2 <- if (has_v) sqrt(s$tau2) * zv2[sch2] else rep(0, nk + nu)
  if (addv) {
    y12 <- y12 + c(v_loc[skc[kc]] + se_e * ec[kc], v2[seq_len(nk)] + se_e * e2[seq_len(nk)])
    y2t <- y2t + v2[nk + seq_len(nu)] + se_e * e2[nk + seq_len(nu)]
  }
  if (!is.null(s$dq) && s$dq != 0) {                               # nonlinear group difference (off by default)
    y12 <- y12 + c(rep(0, nk), s$dq * xc[kc]^2); y2t <- y2t + s$dq * xt[!has1]^2
  }
  yt_ord <- c(yt[has1], yt[!has1])

  ## Estimator 1: SR08 single d (identical to sr08_rep with its defaults)
  fit <- lm(y12 ~ x12 + D12)
  k <- length(coef(fit)); n12 <- length(y12)
  s2hat <- sum(resid(fit)^2) / (n12 - k)
  dhat <- coef(fit)[["D12"]]; vD <- summary(fit)$cov.unscaled["D12", "D12"]
  Q <- U <- dd <- numeric(J)
  for (j in seq_len(J)) {
    sig2 <- if (length(kc) > 0 && n12 > k) (n12 - k) * s2hat / rchisq(1, n12 - k) else 0
    d <- rnorm(1, dhat, sqrt(vD * sig2)); dd[j] <- d
    y0 <- c(yc1[kc], y2t - d)
    Q[j] <- mean(yt_ord) - mean(y0)
    U[j] <- var(yt_ord - y0) / length(yt_ord)
  }
  qbar <- mean(Q); Tvar <- mean(U) + (1 + 1 / J) * var(Q)

  ## Estimator 2: clustered d, y ~ x + D + (1 | school), REML via lme4::lmer. Removes the
  ## twin's non-local school offset and adds the treated school's local offset (BLUPs).
  ## Fallback when lmer errors: the single-d fit with tau2_hat = 0 (flag clus_fallback).
  ## Kenward-Roger variance for d is optional (option kr = TRUE, needs pbkrtest).
  q2 <- se2 <- d2 <- t2 <- s2w <- dsens <- NA_real_; fb <- 0; sing <- NA_real_
  if (nk > 1) {
    g12 <- factor(c(paste0("L", skc[kc]), paste0("N", sch2[seq_len(nk)])))
    dat <- data.frame(y = y12, x = x12, D = D12, g = g12)
    f2 <- tryCatch(suppressMessages(suppressWarnings(lme4::lmer(y ~ x + D + (1 | g), data = dat, REML = TRUE))),
                   error = function(e) NULL)
    ext <- if (is.null(f2)) NULL else tryCatch({   # a degenerate fit can still fail in vcov/VarCorr/ranef
      sing <- as.numeric(lme4::isSingular(f2))
      d2 <- lme4::fixef(f2)[["D"]]
      vd2 <- if (isTRUE(getOption("sr08_cluster.kr")) && requireNamespace("pbkrtest", quietly = TRUE))
               as.matrix(pbkrtest::vcovAdj(f2))["D", "D"] else as.matrix(vcov(f2))["D", "D"]
      vc <- as.data.frame(lme4::VarCorr(f2)); t2 <- vc$vcov[vc$grp == "g"]; s2w <- vc$vcov[vc$grp == "Residual"]
      re <- lme4::ranef(f2)$g; rv <- setNames(re[[1]], rownames(re))
      if (!is.finite(vd2) || vd2 < 0) stop("bad vcov")
      TRUE }, error = function(e) NULL)
    if (is.null(ext)) {                            # lmer errored or its extractors did: single-d fallback
      fb <- 1; d2 <- dhat; vd2 <- vD * s2hat; t2 <- 0; s2w <- s2hat; rv <- numeric(0)
    } else {
      ## Split check (M = Inf: a one-student school cannot separate its intercept from the residual).
      ## GLS d-hat at the fitted ratio tau2/s2w times 4 and divided by 4; report the spread.
      if (!is.finite(s$M) && s2w > 0) {
        Z <- model.matrix(~ 0 + g, dat); X <- model.matrix(~ x + D, dat)
        gls_d <- function(r) { Vi <- solve(diag(nrow(dat)) + r * tcrossprod(Z))
                               b <- solve(crossprod(X, Vi %*% X), crossprod(X, Vi %*% dat$y)); b[3] }
        rr <- max(t2 / s2w, 1e-6); dsens <- tryCatch(abs(gls_d(4 * rr) - gls_d(rr / 4)), error = function(e) NA_real_)
      }
    }
    vk <- unname(rv[paste0("L", skt[!has1])]); vk[is.na(vk)] <- 0              # treated school's local offset
    vj <- unname(rv[paste0("N", sch2[nk + seq_len(nu)])]); vj[is.na(vj)] <- 0  # twin's school (0 if unseen)
    adj <- y2t - vj + vk
    Q2 <- U2 <- numeric(J)
    cl_on_stream(st2, function() for (j in seq_len(J)) {
      y0 <- c(yc1[kc], adj - rnorm(1, d2, sqrt(vd2)))
      Q2[j] <<- mean(yt_ord) - mean(y0); U2[j] <<- var(yt_ord - y0) / length(yt_ord)
    })
    q2 <- mean(Q2); se2 <- sqrt(mean(U2) + (1 + 1 / J) * var(Q2))
  }
  ## Estimator 3: non-local controls with no adjustment (d = 0).  Estimator 4: local only.
  q3 <- mean(yt_ord) - mean(c(yc1[kc], y2t))
  q4 <- if (nk) mean(yt[has1]) - mean(yc1[kc]) else NA_real_
  d_true <- if (nu) mean(s$d0 + s$d1 * xt[!has1] + v2[nk + seq_len(nu)] - v_loc[skt[!has1]]) else NA_real_

  ## Estimators 5-6: X-dependent group difference d(x) = d0 + d1 (x - mean(xt)), centered at the treated
  ## mean so d0 is the difference there. Imputed at the C2 twin's x (= the treated unit's x for exact twins).
  ## All draws use stream st2, after estimator 2's, so estimators 1-4 and S1 are unchanged.
  xbar_t <- mean(xt); xc12 <- x12 - xbar_t; DX <- D12 * xc12; x2t_c <- xt[!has1] - xbar_t
  draw2 <- function(m, S) m + drop(t(chol(S)) %*% rnorm(2))
  mi_x <- function(draw, y2) { Q <- U <- numeric(J)
    for (j in seq_len(J)) { b <- draw(); y0 <- c(yc1[kc], y2 - (b[1] + b[2] * x2t_c))
      Q[j] <- mean(yt_ord) - mean(y0); U[j] <- var(yt_ord - y0) / length(yt_ord) }
    c(mean(Q), sqrt(mean(U) + (1 + 1 / J) * var(Q))) }
  r5 <- r6 <- c(NA_real_, NA_real_); d1_5 <- d1_6 <- NA_real_; fb6 <- 0; sing6 <- NA_real_
  if (nk > 3) {
    fx <- lm(y12 ~ xc12 + D12 + DX); kx <- length(coef(fx))
    bx <- coef(fx)[c("D12", "DX")]
    if (all(is.finite(bx))) {
      s2x <- sum(resid(fx)^2) / (n12 - kx); Vx <- summary(fx)$cov.unscaled[c("D12", "DX"), c("D12", "DX")]
      d1_5 <- bx[[2]]
      r5 <- tryCatch(cl_on_stream(st2, function() mi_x(function() {
              sig2 <- (n12 - kx) * s2x / rchisq(1, n12 - kx); draw2(bx, Vx * sig2) }, y2t)),
            error = function(e) c(NA_real_, NA_real_))
    }
    datx <- data.frame(y = y12, xc = xc12, D = D12, DX = DX,
                       g = factor(c(paste0("L", skc[kc]), paste0("N", sch2[seq_len(nk)]))))
    f6 <- tryCatch(suppressMessages(suppressWarnings(lme4::lmer(y ~ xc + D + DX + (1 | g), data = datx, REML = TRUE))),
                   error = function(e) NULL)
    ext6 <- if (is.null(f6)) NULL else tryCatch({
      sing6 <- as.numeric(lme4::isSingular(f6)); b6 <- lme4::fixef(f6)[c("D", "DX")]
      V6 <- as.matrix(vcov(f6))[c("D", "DX"), c("D", "DX")]; chol(V6)
      re6 <- lme4::ranef(f6)$g; rv6 <- setNames(re6[[1]], rownames(re6)); TRUE }, error = function(e) NULL)
    if (is.null(ext6)) { fb6 <- 1; r6 <- r5; d1_6 <- d1_5 } else {   # fallback: sr08_x
      d1_6 <- b6[[2]]
      vk6 <- unname(rv6[paste0("L", skt[!has1])]); vk6[is.na(vk6)] <- 0
      vj6 <- unname(rv6[paste0("N", sch2[nk + seq_len(nu)])]); vj6[is.na(vj6)] <- 0
      r6 <- tryCatch(cl_on_stream(st2, function() mi_x(function() draw2(b6, V6), y2t - vj6 + vk6)),
                     error = function(e) c(NA_real_, NA_real_))
    }
  }
  ## Estimators 7-8 (Mundlak; on only when the grid has mundlak = TRUE): estimators 5-6 plus XM, the
  ## school mean of x over the C1 units of each school in the d model, centered over the C1 rows (0 for
  ## C2 rows). The C1 slope is then the within-school slope, which school offsets correlated with x
  ## (rho != 0) cannot contaminate. clus_xm adds the treated school's full local offset, BLUP + lambda * XM.
  ## Draws use stream st3, so estimators 1-6 are unchanged.
  do_m <- isTRUE(s$mundlak) && !is.null(st3)
  r7 <- r8 <- c(NA_real_, NA_real_); d1_7 <- d1_8 <- lam7 <- lam8 <- NA_real_; fb8 <- 0; sing8 <- NA_real_
  if (do_m && nk > 3) {
    sk1 <- skc[kc]; mk <- tapply(xc[kc], sk1, mean); cm <- mean(mk[as.character(sk1)])
    XM <- c(unname(mk[as.character(sk1)]) - cm, rep(0, nk))
    fm <- lm(y12 ~ xc12 + D12 + DX + XM); km <- fm$rank
    bm <- coef(fm)[c("D12", "DX")]
    if (all(is.finite(bm)) && n12 > km) {
      s2m <- sum(resid(fm)^2) / (n12 - km); Vm <- summary(fm)$cov.unscaled[c("D12", "DX"), c("D12", "DX")]
      d1_7 <- bm[[2]]; lam7 <- unname(coef(fm)["XM"])
      r7 <- tryCatch(cl_on_stream(st3, function() mi_x(function() {
              sig2 <- (n12 - km) * s2m / rchisq(1, n12 - km); draw2(bm, Vm * sig2) }, y2t)),
            error = function(e) c(NA_real_, NA_real_))
    }
    datm <- data.frame(y = y12, xc = xc12, D = D12, DX = DX, XM = XM,
                       g = factor(c(paste0("L", skc[kc]), paste0("N", sch2[seq_len(nk)]))))
    f8 <- tryCatch(suppressMessages(suppressWarnings(lme4::lmer(y ~ xc + D + DX + XM + (1 | g), data = datm, REML = TRUE))),
                   error = function(e) NULL)
    ext8 <- if (is.null(f8)) NULL else tryCatch({
      sing8 <- as.numeric(lme4::isSingular(f8)); fe8 <- lme4::fixef(f8); b8 <- fe8[c("D", "DX")]; lam8 <- fe8[["XM"]]
      V8 <- as.matrix(vcov(f8))[c("D", "DX"), c("D", "DX")]; chol(V8)
      re8 <- lme4::ranef(f8)$g; rv8 <- setNames(re8[[1]], rownames(re8)); TRUE }, error = function(e) NULL)
    if (is.null(ext8)) { fb8 <- 1; r8 <- r7; d1_8 <- d1_7 } else {   # fallback: sr08_xm
      d1_8 <- b8[[2]]; kt <- as.character(skt[!has1])
      vk8 <- unname(rv8[paste0("L", kt)]) + lam8 * (unname(mk[kt]) - cm); vk8[is.na(vk8)] <- 0
      vj8 <- unname(rv8[paste0("N", sch2[nk + seq_len(nu)])]); vj8[is.na(vj8)] <- 0
      r8 <- tryCatch(cl_on_stream(st3, function() mi_x(function() draw2(b8, V8), y2t - vj8 + vk8)),
                     error = function(e) c(NA_real_, NA_real_))
    }
  }
  ## Check: predicted bias of a single d when d1 != 0: -pi * d1 * (mean x of C2:T twins - mean x of C1 units in the d model)
  pred_bias <- if (nu && nk) -(nu / Nt) * s$d1 * (mean(xt[!has1]) - mean(xc[kc])) else 0

  out <- c(iisb = iisb, pct_c1 = mean(has1),
    q_sr08 = qbar, se_sr08 = sqrt(Tvar), isb_sr08 = qbar^2, d_hat_sr08 = dhat,
    q_clus = q2, se_clus = se2, isb_clus = q2^2, d_hat_clus = d2, tau2_hat = t2, s2w_hat = s2w,
    clus_fallback = fb, clus_singular = sing, d_split_sens = dsens, sig2_e = s$sig2_e,
    q_unadj = q3, isb_unadj = q3^2, q_local = q4, isb_local = q4^2,
    d_true_c2t = d_true, d_err_sr08 = if (nu) mean(dd) - d_true else NA_real_,
    q_sr08x = r5[1], se_sr08x = r5[2], d1_hat_sr08x = d1_5, q_clusx = r6[1], se_clusx = r6[2], d1_hat_clusx = d1_6,
    clusx_fallback = fb6, clusx_singular = sing6, pred_bias = pred_bias)
  if (do_m) out <- c(out, q_sr08xm = r7[1], se_sr08xm = r7[2], d1_hat_sr08xm = d1_7, lam_sr08xm = lam7,
                     q_clusxm = r8[1], se_clusxm = r8[2], d1_hat_clusxm = d1_8, lam_clusxm = lam8,
                     clusxm_fallback = fb8, clusxm_singular = sing8)
  out
}

cl_setting <- function(id, rng, grid, J = 50) {
  s <- grid[id, ]; b <- s$base_id; Nc <- s$Nt * s$ratio
  if (s$Nt / s$n > nrow(rng$zb)) stop("too many schools for cl_rng(maxK)")
  if (is.finite(s$M) && s$M > nrow(rng$zv2)) stop("M larger than cl_rng(maxM)")
  assign(".Random.seed", rng$seeds[[b]], envir = globalenv())   # the rebuild's stream for base_id
  st2 <- new.env(); st2$s <- rng$seeds2[[b]]
  st3 <- if (isTRUE(s$mundlak)) { e <- new.env(); e$s <- parallel::nextRNGSubStream(rng$seeds2[[b]]); e } else NULL
  it <- seq_len(s$Nt); ic <- seq_len(Nc); i2 <- seq_len(2 * s$Nt); t0 <- proc.time()[["elapsed"]]
  r <- sapply(seq_len(rng$reps), function(k)
    cl_rep(zt = rng$zt[it, k], zc = rng$zc[ic, k], zb = rng$zb[, k], zv = rng$zv[, k],
           zv2 = rng$zv2[, k], u2 = rng$u2[i2, k], et = rng$et[it, k], ec = rng$ec[ic, k],
           e2 = rng$e2[i2, k], s = s, st2 = st2, J = J, st3 = st3))
  reps <- data.frame(id = id, base_id = b, rep = seq_len(ncol(r)), t(r), row.names = NULL)
  pr <- function(v) 100 * (1 - mean(r[v, ], na.rm = TRUE) / mean(r["iisb", ]))
  summary <- data.frame(id = id, s, n_reps = ncol(r), pct_c1 = mean(r["pct_c1", ]),
    pct_red_sr08 = pr("isb_sr08"), pct_red_clus = pr("isb_clus"), pct_red_unadj = pr("isb_unadj"),
    pct_red_local = pr("isb_local"), bias_sr08 = mean(r["q_sr08", ]), bias_clus = mean(r["q_clus", ], na.rm = TRUE),
    sd_sr08 = sd(r["q_sr08", ]), se_sr08 = mean(r["se_sr08", ]),
    sd_clus = sd(r["q_clus", ], na.rm = TRUE), se_clus = mean(r["se_clus", ], na.rm = TRUE),
    n_clus_fail = sum(is.na(r["q_clus", ])), n_clus_fallback = sum(r["clus_fallback", ]),
    n_clus_singular = sum(r["clus_singular", ], na.rm = TRUE), d_split_sens_max = suppressWarnings(max(r["d_split_sens", ], na.rm = TRUE)),
    sig2_e_used = r["sig2_e", 1], mse_sr08 = mean(r["q_sr08", ]^2), mse_clus = mean(r["q_clus", ]^2, na.rm = TRUE),
    cover_sr08 = mean(abs(r["q_sr08", ]) <= 1.96 * r["se_sr08", ]), cover_clus = mean(abs(r["q_clus", ]) <= 1.96 * r["se_clus", ], na.rm = TRUE),
    mcse_bias_sr08 = sd(r["q_sr08", ]) / sqrt(ncol(r)),
    bias_sr08x = mean(r["q_sr08x", ], na.rm = TRUE), sd_sr08x = sd(r["q_sr08x", ], na.rm = TRUE),
    rmse_sr08x = sqrt(mean(r["q_sr08x", ]^2, na.rm = TRUE)), cover_sr08x = mean(abs(r["q_sr08x", ]) <= 1.96 * r["se_sr08x", ], na.rm = TRUE),
    bias_clusx = mean(r["q_clusx", ], na.rm = TRUE), sd_clusx = sd(r["q_clusx", ], na.rm = TRUE),
    rmse_clusx = sqrt(mean(r["q_clusx", ]^2, na.rm = TRUE)), cover_clusx = mean(abs(r["q_clusx", ]) <= 1.96 * r["se_clusx", ], na.rm = TRUE),
    mcse_bias_sr08x = sd(r["q_sr08x", ], na.rm = TRUE) / sqrt(sum(!is.na(r["q_sr08x", ]))),
    mcse_bias_clusx = sd(r["q_clusx", ], na.rm = TRUE) / sqrt(sum(!is.na(r["q_clusx", ]))),
    n_sr08x_na = sum(is.na(r["q_sr08x", ])), n_clusx_fallback = sum(r["clusx_fallback", ]),
    n_clusx_singular = sum(r["clusx_singular", ], na.rm = TRUE), mean_pred_bias = mean(r["pred_bias", ]),
    D_sr08 = mean(r["se_sr08", ]) / sd(r["q_sr08", ]), D_clus = mean(r["se_clus", ], na.rm = TRUE) / sd(r["q_clus", ], na.rm = TRUE),
    pred_cover_sr08 = 2 * pnorm(1.96 * mean(r["se_sr08", ]) / sd(r["q_sr08", ])) - 1,
    pred_cover_clus = 2 * pnorm(1.96 * mean(r["se_clus", ], na.rm = TRUE) / sd(r["q_clus", ], na.rm = TRUE)) - 1, mcse_bias_clus = sd(r["q_clus", ], na.rm = TRUE) / sqrt(sum(!is.na(r["q_clus", ]))), sec = proc.time()[["elapsed"]] - t0, row.names = NULL)
  if ("q_sr08xm" %in% rownames(r)) {                       # Mundlak estimators 7-8
    mm <- function(e) { q <- r[paste0("q_", e), ]; se <- r[paste0("se_", e), ]; ok <- !is.na(q)
      setNames(data.frame(mean(q, na.rm = TRUE), sd(q, na.rm = TRUE), sqrt(mean(q^2, na.rm = TRUE)),
                          mean(abs(q) <= 1.96 * se, na.rm = TRUE), sd(q, na.rm = TRUE) / sqrt(sum(ok)), sum(!ok),
                          mean(r[paste0("d1_hat_", e), ], na.rm = TRUE), mean(r[paste0("lam_", e), ], na.rm = TRUE)),
               paste0(c("bias_", "sd_", "rmse_", "cover_", "mcse_bias_", "n_na_", "mean_d1_hat_", "mean_lam_"), e)) }
    summary <- cbind(summary, mm("sr08xm"), mm("clusxm"),
                     n_clusxm_fallback = sum(r["clusxm_fallback", ]), n_clusxm_singular = sum(r["clusxm_singular", ], na.rm = TRUE),
                     mean_d1_hat_sr08x = mean(r["d1_hat_sr08x", ], na.rm = TRUE), mean_d1_hat_clusx = mean(r["d1_hat_clusx", ], na.rm = TRUE))
  }
  list(summary = summary, reps = reps)
}

## S1: tau2 = ICC_x = sig2_e = 0, C2 infinite, pooled matching, vs sr08_rep() on the same stream.
cl_s1_check <- function(base_ids = c(1, 101, 1500), reps = 500, J = 50, seed = 2008,
                        out_dir = file.path("results", "s1_check")) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  rng <- cl_rng(seed, reps); g <- cl_grid(base_ids, cl_factors())
  cols_ref <- c("iisb", "isb", "q", "se", "pct_c1", "d_hat")
  cols_new <- c("iisb", "isb_sr08", "q_sr08", "se_sr08", "pct_c1", "d_hat_sr08")
  out <- list(); per_rep <- list()
  for (i in seq_along(base_ids)) {
    b <- base_ids[i]; s0 <- sr08_grid()[b, ]; Nc <- s0$Nt * s0$ratio
    assign(".Random.seed", rng$seeds[[b]], envir = globalenv())
    ref <- sapply(seq_len(reps), function(k)
      sr08_rep(xt = s0$B / 2 + sqrt(s0$s2t) * rng$zt[seq_len(s0$Nt), k],
               xc = -s0$B / 2 + sqrt(2 - s0$s2t) * rng$zc[seq_len(Nc), k], s = s0, J = J))
    new <- cl_setting(i, rng, g, J)
    A <- unname(ref[cols_ref, ]); B <- unname(t(as.matrix(new$reps[, cols_new])))
    per_rep[[i]] <- data.frame(base_id = b, rep = seq_len(reps), setNames(as.data.frame(t(A)), paste0(cols_ref, "_ref")),
                               new$reps[, cols_new])
    out[[i]] <- data.frame(base_id = b, d1 = s0$d1, Nt = s0$Nt, ratio = s0$ratio, B = s0$B, s2t = s0$s2t, a = s0$a,
      reps = reps, identical = identical(A, B), max_abs_diff = max(abs(A - B)),
      pct_red_ref = 100 * (1 - mean(ref["isb", ]) / mean(ref["iisb", ])),
      pct_red_new = new$summary$pct_red_sr08, pct_red_clus = new$summary$pct_red_clus,
      clus_fail = new$summary$n_clus_fail)
  }
  res <- do.call(rbind, out)
  saveRDS(list(check = res, per_rep = do.call(rbind, per_rep)), file.path(out_dir, "s1_check.rds"))
  L <- c("# S1 check: clustered extension vs the rebuild (sr08_rep)", "",
         paste0("Written ", format(Sys.time(), "%Y-%m-%d %H:%M"), " by `Rscript R/sr08_cluster.R s1`, ",
                R.version.string, ". seed = ", seed, ", reps = ", reps, ", J = ", J,
                ". Extension: tau2 = 0, ICC_x = 0, sig2_e = 0, C2 infinite, pooled matching."), "",
         "Compared per replication: iisb, isb, q, se, pct_c1, d_hat (estimator 1, SR08 single d).", "",
         md_table(transform(res, max_abs_diff = signif(max_abs_diff, 3), pct_red_ref = round(pct_red_ref, 4),
                            pct_red_new = round(pct_red_new, 4), pct_red_clus = round(pct_red_clus, 2))), "",
         if (all(res$identical)) "**PASS: bit-identical on all settings.**" else "**FAIL: see max_abs_diff.**", "",
         "pct_red_clus is the clustered estimator (lme4) on the same data; it is not part of the identity check.")
  writeLines(L, file.path(out_dir, "s1_check.md"))
  print(res)
  invisible(res)
}

## Pilot grid: 54 base settings (Nt = 100, B = 1, d1 in {0, .5, 1}, a in {-1, 0, 1},
## all ratio and s2t) x 96 cluster cells (incl. r2 in {none, .5, .8}) = 5,184 settings.
cl_grid_A <- function()
  cl_grid(base_ids = which(with(sr08_grid(), Nt == 100 & B == 1 & d1 %in% c(0, .5, 1) & a %in% c(-1, 0, 1))),
          f = expand.grid(n = c(10, 20), M = c(5, Inf), icc_x = c(0, .2), tau2 = c(0, .25), sig2_e = 0,
                          rho = 0, within = c(FALSE, TRUE), r2 = c(NA, .5, .8)))

## Main grid: the noisy cells of cl_grid_A (r2 in {.5, .8}) = 3,456 settings.
cl_grid_A4 <- function() { g <- cl_grid_A(); g <- g[!is.na(g$r2), ]; rownames(g) <- NULL; g }

## Confounding grid (rho > 0): the 864 main-grid cells with ICC_x = .2 and tau2 = .25, at rho = .5,
## with the Mundlak estimators on. Estimators 1-6 are as in the main grid except for rho.
cl_grid_A5 <- function() { g <- cl_grid_A4(); g <- g[g$icc_x == .2 & g$tau2 == .25, ]
  g$rho <- .5; g$mundlak <- TRUE; rownames(g) <- NULL; g }

## Parallel runner with checkpoints: one RDS per setting (summary + per-replication rows).
cl_run_par <- function(grid, ids = seq_len(nrow(grid)), out_dir, reps = 500, J = 50, seed = 2008,
                       workers = max(1, parallel::detectCores() - 1)) {
  dir.create(file.path(out_dir, "reps"), recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(out_dir, "progress.log")
  meta <- list(reps = reps, J = J, seed = seed, grid = grid)
  mf <- file.path(out_dir, "meta.rds")
  if (file.exists(mf)) { if (!identical(readRDS(mf), meta)) stop(out_dir, " holds a different design; use another out_dir")
  } else saveRDS(meta, mf)
  ck <- function(id) file.path(out_dir, "reps", sprintf("setting_%05d.rds", id))
  todo <- ids[!file.exists(vapply(ids, ck, ""))]
  sr08_log(log_file, "start: ", length(ids), " settings, ", length(todo), " to run on ", workers,
           " workers, reps = ", reps, ", J = ", J, ", seed = ", seed)
  if (length(todo)) {
    rng <- cl_rng(seed, reps)
    cl <- parallel::makeCluster(min(workers, length(todo)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    files <- normalizePath(file.path("R", c("sr08_appendixB.R", "sr08_cluster.R")), mustWork = TRUE)
    parallel::clusterCall(cl, function(f) { for (x in f) source(x); invisible(NULL) }, files)
    parallel::clusterExport(cl, c("rng", "grid", "J", "out_dir", "log_file", "ck"), envir = environment())
    parallel::parLapplyLB(cl, todo, function(id) {
      res <- tryCatch(cl_setting(id, rng, grid, J), error = function(e) e)
      if (inherits(res, "error")) {
        sr08_log(log_file, "setting ", id, " ERROR: ", conditionMessage(res)); return(NULL) }
      f <- ck(id); saveRDS(res, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f)
      sr08_log(log_file, "setting ", id, " done in ", sprintf("%.1f", res$summary$sec), "s"); NULL
    }, chunk.size = 1)
  }
  done <- ids[file.exists(vapply(ids, ck, ""))]
  summ <- do.call(rbind, lapply(done, function(id) readRDS(ck(id))$summary))
  if (length(done)) write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)
  sr08_log(log_file, "finished: ", length(done), "/", length(ids), " settings on disk")
  summ
}

if (sys.nframe() == 0) {
  mode <- commandArgs(TRUE); mode <- if (length(mode)) mode[1] else "s1"
  out <- file.path("results")
  if (mode == "s1") {
    cl_s1_check()
  } else if (mode == "smoke") {          # 8 settings spread over the grid, reps = 20, J = 5
    g <- cl_grid_A(); ids <- unique(round(seq(1, nrow(g), length.out = 8)))
    r <- cl_run_par(g, ids, file.path(out, "smoke"), reps = 20, J = 5)
    print(r[, c("id", "base_id", "n", "M", "icc_x", "tau2", "within", "pct_c1", "pct_red_sr08",
                "pct_red_clus", "pct_red_unadj", "pct_red_local", "n_clus_fail", "sec")], row.names = FALSE)
    cat(sprintf("rough full-run cost (x25 reps, J effect ignored): %.1f worker-hours for %d settings\n",
                mean(r$sec) * 25 * nrow(g) / 3600, nrow(g)))
  } else if (mode == "smoke_x") {        # main grid: 3 settings (d1 = 0, .5, 1), reps = 20, J = 5
    g <- cl_grid_A4(); ids <- c(which(g$d1 == 0)[1], which(g$d1 == .5)[150], which(g$d1 == 1)[300])
    r <- cl_run_par(g, ids, file.path(out, "smoke_main"), reps = 20, J = 5)
    print(r[, c("id", "d1", "a", "M", "r2", "bias_sr08", "bias_clus", "bias_sr08x", "bias_clusx",
                "mean_pred_bias", "n_sr08x_na", "n_clusx_fallback", "sec")], row.names = FALSE)
  } else if (mode == "full") {           # main grid: noisy cells, reps = 500, J = 50
    r <- cl_run_par(cl_grid_A4(), out_dir = file.path(out, "main_grid"))
    cat(nrow(r), "settings done; summary in results/main_grid/summary.csv\n")
  } else if (mode == "smoke_rho") {      # confounding: 3 settings (d1 = 0, .5, 1), reps = 20, J = 5, 2 workers
    g <- cl_grid_A5(); ids <- c(which(g$d1 == 0)[1], which(g$d1 == .5)[100], which(g$d1 == 1)[200])
    r <- cl_run_par(g, ids, file.path(out, "smoke_confounding"), reps = 20, J = 5, workers = 2)
    print(r[, c("id", "d1", "a", "M", "within", "bias_sr08x", "bias_clusx", "bias_sr08xm", "bias_clusxm",
                "n_na_sr08xm", "n_clusxm_fallback", "sec")], row.names = FALSE)
  } else if (mode == "full_rho") {       # confounding: 864 cells at rho = .5 with Mundlak, reps = 500, J = 50
    w <- as.integer(Sys.getenv("SR08_WORKERS", max(1, parallel::detectCores() - 1)))
    r <- cl_run_par(cl_grid_A5(), out_dir = file.path(out, "confounding"), workers = w)
    cat(nrow(r), "settings done; summary in results/confounding/summary.csv\n")
  } else if (mode == "full_v3") {        # v3 grid (kept for reproducibility), reps = 500, J = 50
    r <- cl_run_par(cl_grid_A(), out_dir = file.path(out, "pilot_v3"))
    cat(nrow(r), "settings done; summary in results/pilot_v3/summary.csv\n")
  } else stop("usage: Rscript R/sr08_cluster.R [s1|smoke|smoke_x|full|full_v3|smoke_rho|full_rho]")
}
