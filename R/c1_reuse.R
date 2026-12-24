# c1_reuse.R
# Test: does reusing the matched C1 units, as local controls and in the C1:C2 group for d,
# explain the SR08 SE being about 11% too small at tau2 = 0 (the offsets run of R/mechanism.R)?
# Sources R/sr08_cluster.R and R/mechanism.R (grid) and edits neither.
# Author: Qiu Wang. License: MIT.
#
# Algebra. cl_rep() builds the C1:C2 group from the matched C1 units kc themselves (same
# outcomes yc1[kc]) plus exact C2 twins, so d-hat = mean twin difference and
#   q = ybar_T - ybar_C1(kc) - pi * (ybar_C2:T - ybar_C2:C1),  pi = n_u / N_T.
# yc1[kc] enters twice: weight -(1 - pi) as local controls and -pi inside pi * d-hat.
# At tau2 = 0 with noise variance s2 and n_k local pairs:
#   Var(q | design) = 2 s2 / n_k
#   SR08 counts     2 s2 (1 - pi + pi^2) / n_k   (pair variance + between-imputation),
# missing the covariance 2 pi (1 - pi) s2 / n_k = 2 n_u s2 / N_T^2. So SE / SD ~ sqrt(1 - pi (1 - pi)).
#
# Per replication, three versions:
#   (a) SR08 as in cl_rep() (reproduced; guarded against the offsets-run checkpoints to 1e-10),
#   (b) held-out: each school's C1 split at random into halves A and B; T matched to A for the
#       local controls and, separately, to B for the C1:C2 group, so no C1 unit is used twice,
#   (c) SR08 with the covariance term added: T + 2 n_u s2hat / N_T^2 (s2hat from the d model).
# Draws for (b) (split and imputations) come from their own substream, so (a) is unchanged.
#
# Usage (repo root):  Rscript R/c1_reuse.R check | full | report [report_dir]
#   check: 2 designs x 50 reps, one process.  full: 36 tau2 = 0 designs x 2,000 reps, 2 workers.
#   Per-replication output: results/c1_reuse/reps/. Report: results/c1_reuse/c1_reuse_report.md.
#
# Inexact twins:
#   Rscript R/c1_reuse.R check_inexact | inexact [workers] | report_inexact
#   Each C2 twin's x is the matched unit's x plus delta = jit * sd(x_T) * U, with U ~ Uniform(-1, 1)
#   drawn from its own substream (same U for every jit, so jit levels are paired). jit = .2 is the
#   caliper; .5 is a stress level. The d model y ~ x + D then adjusts for the twin gap; SR08's
#   imputation y2t - d does not. Only versions (a) and (c) are run; (b) is skipped when jit > 0.
#   Output: results/c1_reuse_inexact/. v_true and v_cnt stay the exact-twin formulas (the prediction).

if (!exists("cl_rep")) source(file.path("R", "sr08_cluster.R"))
if (!exists("c23_grid")) source(file.path("R", "mechanism.R"))

## SR08 estimator 1 (cl_rep lines for Estimator 1); nd = number of C1 units in the d model.
cr_mi <- function(y12, x12, D12, yt_ord, yloc, y2t, nd, J) {
  fit <- lm(y12 ~ x12 + D12)
  k <- length(coef(fit)); n12 <- length(y12)
  s2hat <- sum(resid(fit)^2) / (n12 - k)
  dhat <- coef(fit)[["D12"]]; vD <- summary(fit)$cov.unscaled["D12", "D12"]
  Q <- U <- numeric(J)
  for (j in seq_len(J)) {
    sig2 <- if (nd > 0 && n12 > k) (n12 - k) * s2hat / rchisq(1, n12 - k) else 0
    d <- rnorm(1, dhat, sqrt(vD * sig2))
    y0 <- c(yloc, y2t - d)
    Q[j] <- mean(yt_ord) - mean(y0)
    U[j] <- var(yt_ord - y0) / length(yt_ord)
  }
  c(q = mean(Q), Tvar = mean(U) + (1 + 1 / J) * var(Q), s2hat = s2hat)
}

cr_rep <- function(zt, zc, zb, et, ec, e2, s, st4, J = 50, caliper_sd = 0.2, a0 = "stuart", st5 = NULL, jit = 0) {
  stopifnot(s$tau2 == 0, isTRUE(s$within))
  Nt <- length(zt); Nc <- length(zc)
  if (!is.null(s$r2) && !is.na(s$r2)) { a0 <- "linear"; s$sig2_e <- cl_sig2e(s) }
  skt <- ceiling(seq_len(Nt) / s$n); skc <- ceiling(seq_len(Nc) / (s$ratio * s$n)); K <- max(skt)
  if (s$icc_x > 0) {
    zt <- sqrt(1 - s$icc_x) * zt + sqrt(s$icc_x) * zb[skt]
    zc <- sqrt(1 - s$icc_x) * zc + sqrt(s$icc_x) * zb[skc]
  }
  xt <- s$B / 2 + sqrt(s$s2t) * zt; xc <- -s$B / 2 + sqrt(2 - s$s2t) * zc
  my <- function(x, D) mu_y(x, s$a, s$d0, s$d1, D = D, a0 = a0)
  se_e <- sqrt(s$sig2_e)
  yt <- my(xt, 0) + se_e * et; yc1 <- my(xc, 0) + se_e * ec
  cal <- caliper_sd * sd(xt)
  match_in <- function(pool) {                       # within-school greedy caliper match to C1 subset
    m <- rep(NA_integer_, Nt)
    for (k in seq_len(K)) { it <- which(skt == k); ic <- which(skc == k & pool)
      if (length(ic)) m[it] <- ic[greedy_caliper(xt[it], xc[ic], cal)] }
    m
  }
  ## (a) SR08 as in cl_rep (global stream)
  m <- match_in(rep(TRUE, Nc)); has1 <- !is.na(m); kc <- m[has1]; nk <- length(kc); nu <- sum(!has1)
  ## Inexact twins: Nt uniforms per replication (nk + nu = Nt), first nk for the C1:C2 twins.
  dlt <- if (jit > 0) jit * sd(xt) * cl_on_stream(st5, function() runif(Nt, -1, 1)) else numeric(Nt)
  dw <- dlt[seq_len(nk)]; dv <- dlt[nk + seq_len(nu)]
  x12 <- c(xc[kc], xc[kc] + dw); D12 <- rep(0:1, each = nk)
  y12 <- my(x12, D12) + c(se_e * ec[kc], se_e * e2[seq_len(nk)])
  y2t <- my(xt[!has1] + dv, 1) + se_e * e2[nk + seq_len(nu)]
  ra <- cr_mi(y12, x12, D12, c(yt[has1], yt[!has1]), yc1[kc], y2t, nk, J)
  ## (b) held-out C1 halves (own stream); skipped for inexact twins
  rb <- if (jit > 0) c(q = NA, Tvar = NA, s2hat = NA, pi = NA, nkA = NA, nkB = NA) else cl_on_stream(st4, function() {
    inA <- logical(Nc)
    for (k in seq_len(K)) { ic <- which(skc == k); n <- length(ic)
      nA <- n %/% 2 + (n %% 2) * rbinom(1, 1, .5); inA[ic[sample.int(n, nA)]] <- TRUE }
    mA <- match_in(inA); mB <- match_in(!inA)
    h <- !is.na(mA); kA <- mA[h]; nuA <- sum(!h); kB <- mB[!is.na(mB)]; nkB <- length(kB)
    if (nkB < 3) return(c(q = NA, Tvar = NA, s2hat = NA, pi = nuA / Nt, nkA = length(kA), nkB = nkB))
    xb <- c(xc[kB], xc[kB]); Db <- rep(0:1, each = nkB)
    yb <- my(xb, Db) + c(se_e * ec[kB], se_e * e2[seq_len(nkB)])
    y2b <- my(xt[!h], 1) + se_e * e2[Nt + seq_len(nuA)]          # twins' noise disjoint from B's
    c(cr_mi(yb, xb, Db, c(yt[h], yt[!h]), yc1[kA], y2b, nkB, J), pi = nuA / Nt, nkA = length(kA), nkB = nkB)
  })
  pi <- nu / Nt
  c(pi = pi, nk = nk, nu = nu, sig2 = s$sig2_e, jit = jit, mean_dw = if (nk) mean(dw) else NA, mean_dv = if (nu) mean(dv) else NA,
    q_a = ra[["q"]], se_a = sqrt(ra[["Tvar"]]), s2hat = ra[["s2hat"]],
    se_c = sqrt(ra[["Tvar"]] + 2 * nu * ra[["s2hat"]] / Nt^2),
    v_true = 2 * s$sig2_e / nk, v_cnt = 2 * s$sig2_e * (1 - pi + pi^2) / nk,
    pi_b = rb[["pi"]], nkA = rb[["nkA"]], nkB = rb[["nkB"]], q_b = rb[["q"]], se_b = sqrt(rb[["Tvar"]]))
}

## One tau2 = 0 design (a mechanism grid row); same global stream as the offsets run, so (a) must match it.
cr_design <- function(id, rng, grid, J = 50, nrep = rng$reps, stage1 = file.path("results", "mechanism", "offsets"),
                      jit = 0) {
  s <- grid[id, ]; b <- s$base_id; Nc <- s$Nt * s$ratio
  assign(".Random.seed", rng$seeds[[b]], envir = globalenv())
  st4 <- new.env(); st4$s <- parallel::nextRNGSubStream(parallel::nextRNGSubStream(rng$seeds2[[b]]))
  st5 <- new.env(); st5$s <- parallel::nextRNGSubStream(st4$s)          # inexact-twin gaps
  it <- seq_len(s$Nt); ic <- seq_len(Nc); i2 <- seq_len(2 * s$Nt); t0 <- proc.time()[["elapsed"]]
  r <- t(sapply(seq_len(nrep), function(k)
    cr_rep(rng$zt[it, k], rng$zc[ic, k], rng$zb[, k], rng$et[it, k], rng$ec[ic, k], rng$e2[i2, k], s, st4, J,
           st5 = st5, jit = jit)))
  ref <- readRDS(file.path(stage1, "reps", sprintf("setting_%05d.rds", id)))$reps[seq_len(nrep), ]
  gap <- max(abs(r[, "q_a"] - ref$q_sr08), abs(r[, "se_a"] - ref$se_sr08))
  if (jit == 0 && !(gap < 1e-10)) stop("design ", id, ": (a) differs from the offsets run by ", gap)
  list(setting = s, reps = data.frame(id = id, rep = seq_len(nrep), r), gap = if (jit == 0) gap else NA_real_,
       sec = proc.time()[["elapsed"]] - t0)
}

## Summary per design and report.
cr_summ <- function(x) {
  r <- x$reps; s <- x$setting; z <- 1.96; R <- nrow(r)
  rat <- function(se, q) sqrt(mean(se^2, na.rm = TRUE)) / sd(q, na.rm = TRUE)
  data.frame(id = s$id %||% r$id[1], s2t = s$s2t, icc_x = s$icc_x, ratio = s$ratio, n = s$n, K = s$Nt / s$n,
    pi_a = mean(r$pi), sd_a = sd(r$q_a), sd_pred = sqrt(mean(r$v_true)),
    ratio_a = rat(r$se_a, r$q_a), ratio_pred = sqrt(mean(r$v_cnt) / mean(r$v_true)),
    cover_a = mean(abs(r$q_a) <= z * r$se_a),
    pi_b = mean(r$pi_b), ratio_b = rat(r$se_b, r$q_b), cover_b = mean(abs(r$q_b) <= z * r$se_b, na.rm = TRUE),
    nb_na = sum(is.na(r$q_b)),
    ratio_c = rat(r$se_c, r$q_a), cover_c = mean(abs(r$q_a) <= z * r$se_c),
    mcse_ratio = rat(r$se_a, r$q_a) / sqrt(2 * (R - 1)), gap = x$gap)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

cr_report <- function(out = file.path("results", "c1_reuse"), rep_dir = file.path("results", "c1_reuse")) {
  f <- list.files(file.path(out, "reps"), full.names = TRUE)
  S <- do.call(rbind, lapply(f, function(p) cr_summ(readRDS(p))))
  write.csv(S, file.path(out, "summary.csv"), row.names = FALSE)
  cols <- c("pi_a", "ratio_a", "ratio_pred", "cover_a", "pi_b", "ratio_b", "cover_b", "ratio_c", "cover_c")
  A <- aggregate(S[, cols], S[, c("ratio", "n")], mean); A <- A[order(A$ratio, A$n), ]
  names(A)[1:2] <- c("N_C1/N_T", "school size")
  r3 <- function(d) { d[] <- lapply(d, function(v) if (is.numeric(v)) round(v, 3) else v); d }
  all <- colMeans(S[, cols])
  dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
  L <- c("# C1 reuse and the SR08 SE at tau2 = 0",
    "",
    sprintf("Written %s with R/c1_reuse.R. %d designs (the tau2 = 0 cells of the offsets run; rho and M do not matter at tau2 = 0) x %d replications, seed 2008. Per-replication output: results/c1_reuse/reps/.",
            format(Sys.time(), "%Y-%m-%d %H:%M"), nrow(S), nrow(readRDS(f[1])$reps)),
    "",
    "## Question",
    "",
    "The offsets run found the SR08 SE about 11% too small at tau2 = 0 (SE/SD = 0.887, coverage 0.915). In `cl_rep()` the C1 units in the d model are the matched local controls `kc` themselves (same outcomes `yc1[kc]`), with exact C2 twins. Does that reuse explain the gap?",
    "",
    "## Prediction (written before the run)",
    "",
    "With exact twins, d-hat is the mean twin difference, and the estimate reduces to q = ybar_T - ybar_C1(kc) - pi (ybar_C2:T - ybar_C2:C1), with pi the share of treated units matched to C2. Each matched C1 outcome enters twice: with weight -(1 - pi) as a local control and -pi inside pi * d-hat. At tau2 = 0, with noise variance s2 and n_k local pairs:",
    "",
    "- true variance: Var(q | design) = 2 s2 / n_k;",
    "- SR08 counts 2 s2 (1 - pi + pi^2) / n_k (pair variance plus between-imputation variance);",
    "- the missing piece is the covariance 2 pi (1 - pi) s2 / n_k = 2 n_u s2 / N_T^2;",
    "- so SE/SD should be about sqrt(1 - pi (1 - pi)): 0.87 at pi = .5, 0.88 at pi = .65, 0.92 at pi = .82.",
    "",
    "## Versions compared",
    "",
    sprintf("- (a) SR08 as in the offsets run (reproduced exactly: largest difference from its checkpoints %.1e).", max(S$gap)),
    "- (b) Held-out: each school's C1 split at random into halves A and B; T matched to A for the local controls and, separately, to B for the C1:C2 group. No C1 unit is used twice. Halving the local pool raises pi.",
    "- (c) SR08 with the covariance term added to its variance: T + 2 n_u s2hat / N_T^2, s2hat from the d model.",
    "",
    "## Results",
    "",
    sprintf("**Answer: %s.** Predicted SE/SD %.3f, observed %.3f; removing the reuse (b) gives %.3f and adding the covariance term (c) gives %.3f, with coverage %.3f and %.3f.",
            if (abs(all[["ratio_a"]] - all[["ratio_pred"]]) < .02 && abs(all[["ratio_c"]] - 1) < .03) "yes, reusing the matched C1 units explains the gap" else "not fully; see the table",
            all[["ratio_pred"]], all[["ratio_a"]], all[["ratio_b"]], all[["ratio_c"]], all[["cover_b"]], all[["cover_c"]]),
    "",
    sprintf("All designs: SE/SD (a) %.3f (predicted %.3f), (b) %.3f, (c) %.3f. Coverage of the 95%% interval: (a) %.3f, (b) %.3f, (c) %.3f. Monte Carlo SE of each design's SE/SD is about %.3f; of coverage about 0.005.",
            all[["ratio_a"]], all[["ratio_pred"]], all[["ratio_b"]], all[["ratio_c"]],
            all[["cover_a"]], all[["cover_b"]], all[["cover_c"]], mean(S$mcse_ratio)),
    "",
    "By local-control ratio and school size (averaged over s2t and ICC_x):",
    "",
    md_table(r3(A)),
    "",
    sprintf("The true-variance formula 2 s2 / n_k gives SD %.4f against an observed %.4f (mean over designs). Designs where (b) had too few B matches in a replication: %d replications in total.",
            mean(S$sd_pred), mean(S$sd_a), sum(S$nb_na)),
    "",
    "Columns: pi_a, pi_b = share matched to C2 in (a), (b); ratio_* = sqrt(mean SE^2) / SD of the estimate; ratio_pred = sqrt(1 - pi(1 - pi)) form, averaged as variances; cover_* = coverage of estimate +/- 1.96 SE (truth 0). All designs: results/c1_reuse/summary.csv.")
  writeLines(L, file.path(rep_dir, "c1_reuse_report.md"))
  invisible(S)
}

## ---- Inexact twins: summary, report, task ----
cr_ck_i <- function(out_i, id, jit) file.path(out_i, "reps", sprintf("design_%05d_j%03d.rds", id, round(100 * jit)))
cr_report_inexact <- function(out_i = file.path("results", "c1_reuse_inexact"), out0 = file.path("results", "c1_reuse"),
                              rep_dir = file.path("results", "c1_reuse"), z = 1.96) {
  f <- list.files(file.path(out_i, "reps"), pattern = "^design_.*\\.rds$", full.names = TRUE)
  S <- do.call(rbind, lapply(f, function(p) {
    x <- readRDS(p); r <- x$reps; R <- nrow(r)
    r0 <- readRDS(file.path(out0, "reps", sprintf("design_%05d.rds", r$id[1])))$reps   # exact twins, same draws
    stopifnot(identical(r0$rep, r$rep))
    dq <- r$q_a - r0$q_a; cc <- mean(abs(r$q_a) <= z * r$se_c)
    data.frame(jit = x$jit, cr_summ(x)[, c("id", "s2t", "icc_x", "ratio", "n", "pi_a", "ratio_a", "ratio_pred", "cover_a",
                                          "ratio_c", "cover_c")],
               ratio_a0 = sqrt(mean(r0$se_a^2)) / sd(r0$q_a), cover_c0 = mean(abs(r0$q_a) <= z * r0$se_c),
               bias_a = mean(r$q_a), pbias = mean(dq), mcse_pbias = sd(dq) / sqrt(R), mcse_cover = sqrt(cc * (1 - cc) / R),
               sd_dv = sd(r$mean_dv, na.rm = TRUE))
  }))
  S$p_cover_c <- abs(S$cover_c - .95) <= 2 * sqrt(.95 * .05 / 2000)
  S$p_ratio <- abs(S$ratio_a - S$ratio_a0) <= .02
  S$p_pbias <- abs(S$pbias) <= 2 * S$mcse_pbias
  write.csv(S, file.path(out_i, "summary.csv"), row.names = FALSE)
  r3 <- function(d) { d[] <- lapply(d, function(v) if (is.numeric(v)) round(v, 3) else v); d }
  cols <- c("pi_a", "ratio_a0", "ratio_a", "cover_a", "ratio_c", "cover_c0", "cover_c", "pbias", "p_cover_c", "p_ratio", "p_pbias")
  A <- aggregate(S[, cols], S[, c("jit", "ratio", "n")], mean); A <- A[order(A$jit, A$ratio, A$n), ]
  B <- aggregate(S[, cols], S["jit"], mean)
  L <- c("# C1 reuse with inexact C2 twins (tau2 = 0)", "",
    sprintf("Written %s with `Rscript R/c1_reuse.R inexact`. %d design x jit runs, %d replications each, seed 2008, paired with the exact-twin run (results/c1_reuse). All rows: results/c1_reuse_inexact/summary.csv.",
            format(Sys.time(), "%Y-%m-%d %H:%M"), nrow(S), nrow(readRDS(f[1])$reps)), "",
    "Each C2 twin's x is the matched unit's x plus jit * sd(x_T) * U, U ~ Uniform(-1, 1) (jit = .2 is the caliper). SR08 as coded: the d model y ~ x + D adjusts for the twin gap; the imputation y2t - d does not. se_c = sqrt(T + 2 n_u s2hat / N_T^2).", "",
    "## Pass shares, by jit", "",
    md_table(r3(B)), "",
    "p_cover_c: se_c coverage within 2 MCSE (0.0097) of 0.95. p_ratio: SR08 SE/SD within 0.02 of the exact-twin value. p_pbias: paired bias q(jit) - q(exact) within 2 MCSE of 0.", "",
    "## By jit x N_C1/N_T x school size", "",
    md_table(r3(A)), "",
    "Columns: ratio_a0, ratio_a = SR08 sqrt(mean SE^2)/SD with exact and inexact twins; cover_a = SR08 coverage; ratio_c, cover_c = with the C1-reuse term (cover_c0 = exact twins); pbias = mean paired q(jit) - q(exact) (truth 0 in both).")
  writeLines(L, file.path(out_i, "report.md"))
  if (dir.exists(rep_dir)) file.copy(file.path(out_i, "report.md"), file.path(rep_dir, "c1_reuse_inexact_report.md"), overwrite = TRUE)
  invisible(S)
}
cr_task_i <- function(tk) {                       # top level; tk = c(id, jit)
  f <- cr_ck_i(out_i, tk[1], tk[2]); if (file.exists(f)) return(TRUE)
  res <- cr_design(tk[1], rng, grid, jit = tk[2]); res$jit <- tk[2]
  saveRDS(res, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); TRUE
}

cr_task_w <- function(id) {                       # top level, so parLapplyLB sends no environment
  f <- file.path(out, "reps", sprintf("design_%05d.rds", id)); if (file.exists(f)) return(TRUE)
  res <- cr_design(id, rng, grid); saveRDS(res, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); TRUE
}

if (sys.nframe() == 0) {
  a <- commandArgs(TRUE); mode <- if (length(a)) a[1] else "check"
  out <- file.path("results", "c1_reuse"); dir.create(file.path(out, "reps"), recursive = TRUE, showWarnings = FALSE)
  rep_dir <- if (length(a) >= 2) a[2] else file.path("results", "c1_reuse")
  grid <- c23_grid(); grid$id <- seq_len(nrow(grid))
  ids <- which(grid$tau2 == 0 & grid$rho == 0 & !is.finite(grid$M))
  if (mode == "check") {
    rng <- cl_rng(2008, 2000)
    for (id in ids[c(1, length(ids))]) {
      x <- cr_design(id, rng, grid, nrep = 50)
      cat(sprintf("design %d: gap %.1e, %.1f s for 50 reps\n", id, x$gap, x$sec)); print(cr_summ(x), digits = 3)
    }
  } else if (mode == "full") {
    rng <- cl_rng(2008, 2000)
    cl <- parallel::makeCluster(2); on.exit(parallel::stopCluster(cl), add = TRUE)
    files <- normalizePath(file.path("R", c("sr08_appendixB.R", "sr08_cluster.R", "mechanism.R", "c1_reuse.R")), mustWork = TRUE)
    parallel::clusterCall(cl, function(f) { for (x in f) source(x); invisible(NULL) }, files)
    parallel::clusterExport(cl, c("rng", "grid", "out"))
    ok <- unlist(parallel::parLapplyLB(cl, ids, cr_task_w, chunk.size = 1))
    cat(sum(ok), "of", length(ids), "designs on disk\n")
    cr_report(out, rep_dir)
  } else if (mode == "report") { cr_report(out, rep_dir)
  } else if (mode == "check_inexact") {
    rng <- cl_rng(2008, 2000)
    for (j in c(0, .2, .5)) {
      x <- cr_design(ids[1], rng, grid, nrep = 50, jit = j)
      r <- x$reps; cat(sprintf("design %d, jit %.1f: gap %s, %.1f s; SE/SD %.3f, se_c SE/SD %.3f, mean q %.4f, sd(mean dv) %.4f\n",
                               ids[1], j, format(x$gap), x$sec, sqrt(mean(r$se_a^2)) / sd(r$q_a), sqrt(mean(r$se_c^2)) / sd(r$q_a),
                               mean(r$q_a), sd(r$mean_dv, na.rm = TRUE)))
    }
  } else if (mode == "inexact") {
    w <- if (length(a) >= 2) as.integer(a[2]) else 2L
    out_i <- file.path("results", "c1_reuse_inexact"); dir.create(file.path(out_i, "reps"), recursive = TRUE, showWarnings = FALSE)
    tasks <- lapply(as.vector(t(outer(ids, c(.2, .5), function(i, j) paste(i, j)))), function(v) as.numeric(strsplit(v, " ")[[1]]))
    rng <- cl_rng(2008, 2000)
    cl <- parallel::makeCluster(w); on.exit(parallel::stopCluster(cl), add = TRUE)
    files <- normalizePath(file.path("R", c("sr08_appendixB.R", "sr08_cluster.R", "mechanism.R", "c1_reuse.R")), mustWork = TRUE)
    parallel::clusterCall(cl, function(f) { for (x in f) source(x); invisible(NULL) }, files)
    parallel::clusterExport(cl, c("rng", "grid", "out_i"), envir = environment())
    ok <- unlist(parallel::parLapplyLB(cl, tasks, cr_task_i, chunk.size = 1))
    cat(sum(ok), "of", length(tasks), "design x jit runs on disk\n")
    cr_report_inexact(out_i, out, rep_dir)
  } else if (mode == "report_inexact") cr_report_inexact(file.path("results", "c1_reuse_inexact"), out, rep_dir)
}
