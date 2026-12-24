# exact_mcse.R: exact MCSEs for the cell means in Tables 2-4 and Figures 2-4.
# Settings in a cell share their random draws (replication k of every setting uses column k of the same streams),
# so the old MCSE of a cell mean, sqrt(sum of the settings' MCSE^2)/k, treated correlated settings as independent and
# was too small. Here a cell mean over settings s is written as a mean over replications k:
#   c_k = mean over s of (u_sk - m_s) * R / R_s   (m_s = the setting's mean over its R_s non-missing replications),
#   MCSE = sqrt(sum_k c_k^2 / (R (R - 1)))        (= sd of the per-replication cell mean / sqrt(R) when nothing is missing).
# The variance ratio uses the delta method on the same per-replication terms. Point estimates are the old means over
# settings; every one is checked against the saved results. Reads saved results only; writes report/results/exact_mcse.csv.
source("report/R/style.R")
t0 <- proc.time()[["elapsed"]]
z <- 1.96; gap <- c()                                    # gap: largest |recomputed point - saved point| per check
chk <- function(what, a, b) { g <- max(abs(a - b), na.rm = TRUE); gap[what] <<- g; if (!(g < 1e-9)) stop(what, ": point differs by ", g) }
cellU <- function(U) { U <- as.matrix(U); R <- nrow(U); S <- ncol(U); ns <- colSums(!is.na(U)); m <- colMeans(U, na.rm = TRUE)
  C <- sweep(U, 2, m) * matrix(R / ns, R, S, byrow = TRUE); C[is.na(C)] <- 0; ck <- rowMeans(C)
  v <- apply(U, 2, var, na.rm = TRUE)
  data.frame(point = mean(m), mcse_old = sqrt(sum(v / ns)) / S, mcse_exact = sqrt(sum(ck^2) / (R * (R - 1))), settings = S, R = R) }
cellVR <- function(D, V) { R <- nrow(D); S <- ncol(D); stopifnot(!anyNA(D), !anyNA(V))
  db <- colMeans(D); v <- apply(D, 2, var); Vb <- colMeans(V); vr <- v / Vb; M <- function(x) matrix(x, R, S, byrow = TRUE)
  IF <- (sweep(D, 2, db)^2 - M(v)) / M(Vb) - sweep(V, 2, Vb) * M(vr / Vb); ck <- rowMeans(IF); ck <- ck - mean(ck)
  data.frame(point = mean(vr), mcse_old = sqrt(sum((vr * sqrt(2 / (R - 1)))^2)) / S, mcse_exact = sqrt(sum(ck^2) / (R * (R - 1))), settings = S, R = R) }
out <- list(); put <- function(keys, res) out[[length(out) + 1]] <<- cbind(as.data.frame(keys), res)
cov_ind <- function(q, se) { r <- abs(q) <= z * se; storage.mode(r) <- "double"; r }   # keeps matrix shape; NA where q or se is NA
## read the listed columns of a set of per-replication files into R x S matrices
grab <- function(files, cols) { L <- lapply(files, function(f) { r <- readRDS(f)$reps; stopifnot(identical(as.integer(r$rep), seq_len(nrow(r)))); r[cols] })
  setNames(lapply(cols, function(cc) sapply(L, function(r) r[[cc]])), cols) }

## 1. Main grid without school confounding (rho_xz = 0), 500 replications ----------------------------------------------
V4 <- paste0(RES, "main_grid"); v4 <- read.csv(paste0(V4, "/summary.csv")); stopifnot(identical(v4$id, seq_len(nrow(v4))))
Q4 <- grab(sprintf("%s/reps/setting_%05d.rds", V4, v4$id), c("q_sr08", "q_sr08x", "q_clus"))
e4 <- c(sr08 = "q_sr08", sr08x = "q_sr08x", clus = "q_clus")
for (e in names(e4)) chk(paste0("v4 setting bias ", e), colMeans(Q4[[e4[e]]], na.rm = TRUE), v4[[paste0("bias_", e)]])
key <- c("d1", "ratio", "s2t", "a", "n", "M", "icc_x", "within", "r2")
P <- merge(v4[v4$d1 == 0 & v4$tau2 == 0, ], v4[v4$d1 == 0 & v4$tau2 == .25, ], by = key, suffixes = c("0", "1")); stopifnot(nrow(P) == 576)
for (s in c(.5, 1, 1.5)) { p <- P[P$s2t == s, ]
  for (e in names(e4)) { res <- cellU(Q4[[e4[e]]][, p$id1] - Q4[[e4[e]]][, p$id0])
    chk(paste("offset pair", e, s), res$point, mean(p[[paste0("bias_", e, "1")]] - p[[paste0("bias_", e, "0")]]))
    put(list(item = "offset_pair", est = e, stat = "bias", s2t = s), res) } }
for (d in c(.5, 1)) for (s in c(.5, 1, 1.5)) { ii <- v4$id[v4$d1 == d & v4$s2t == s]; stopifnot(length(ii) == 384)
  for (e in names(e4)) { res <- cellU(Q4[[e4[e]]][, ii]); chk(paste("d1", e, d, s), res$point, mean(v4[[paste0("bias_", e)]][ii]))
    put(list(item = "d1", est = e, stat = "bias", d1 = d, s2t = s), res) } }
rm(Q4)

## 2. Mechanism runs with a curved gap (curved_gap), tau2 = 0, paired with dq = 0 ----------------------------------------
S3 <- paste0(RES, "mechanism/curved_gap"); g3 <- readRDS(paste0(S3, "/meta.rds"))$grid; s3 <- read.csv(paste0(S3, "/results.csv"))
x3 <- s3[s3$tau2 == 0, ]; x3$i0 <- sapply(x3$id, function(i) { j <- which(g3$pair == g3$pair[i] & g3$dq == 0 & g3$tau2 == 0); stopifnot(length(j) == 1); j })
e3 <- c(sr08 = "q_sr08", sr08x = "q_sr08x", clus = "q_clus", local = "q_local")
F3 <- function(i) sprintf("%s/reps/setting_%05d.rds", S3, i)
Q31 <- grab(F3(x3$id), e3); Q30 <- grab(F3(x3$i0), e3)
for (dq in c(.1, .25)) for (s in c(.5, 1, 1.5)) { w <- which(x3$dq == dq & x3$s2t == s); stopifnot(length(w) == 24)
  for (e in names(e3)) { res <- cellU(Q31[[e3[e]]][, w] - Q30[[e3[e]]][, w])
    chk(paste("dq", e, dq, s), res$point, mean(x3[[paste0("pbias_", e)]][w])); put(list(item = "dq", est = e, stat = "bias", dq = dq, s2t = s), res) } }

## 3. Mechanism runs, offsets (offsets, tau1_c2share, school_size): paired with the tau2 = 0 row of the same cell -------------------------
stg <- function(st, NT) { D <- paste0(RES, "mechanism/", st); g <- readRDS(paste0(D, "/meta.rds"))$grid; x <- read.csv(paste0(D, "/results.csv"))
  k <- if (!is.null(g$pair)) g$pair else g$cell
  x$i0 <- sapply(x$id, function(i) { j <- which(k == k[i] & g$tau2 == 0); stopifnot(length(j) == 1); j })
  x$file1 <- sprintf("%s/reps/setting_%05d.rds", D, x$id); x$file0 <- sprintf("%s/reps/setting_%05d.rds", D, x$i0); x$NT <- NT; x$stage <- st; x }
X <- list(stg("offsets", 200), stg("tau1_c2share", 200), stg("school_size", 180)); cm <- Reduce(intersect, lapply(X, names)); X <- do.call(rbind, lapply(X, function(d) d[cm]))
## Table 3 rows: rho_xz = 0, rho_phi_zeta = 0, tau2 > 0;  Figure 4A rows: rho_xz = .5, ICC_x = .2, rho_phi_zeta = 0, tau2 > 0 (offsets and tau1_c2share)
use <- (X$rho == 0 & X$r_pi == 0 & X$tau2 > 0) | (X$rho == .5 & X$icc_x == .2 & X$r_pi == 0 & X$tau2 > 0 & X$stage != "school_size")
X <- X[use, ]
rd1 <- function(f) { r <- readRDS(f)$reps; stopifnot(identical(as.integer(r$rep), seq_len(nrow(r))))
  data.frame(q = r$q_sr08, se = r$se_sr08, qc = r$q_clus, sec = r$se_clus, se_c = if (is.null(r$se_c)) NA_real_ else r$se_c,
             boot = r$cover_boot, plug = r$q_plug, V = r$V_true) }
R1 <- lapply(X$file1, rd1); R0 <- lapply(X$file0, rd1)
M1 <- function(v) sapply(R1, function(r) r[[v]]); M0 <- function(v) sapply(R0, function(r) r[[v]])
dq_all <- M1("q") - M0("q"); chk("mechanism bias_dq", colMeans(dq_all), X$bias_dq)
I_sr <- cov_ind(M1("q"), M1("se")); I_cl <- cov_ind(M1("qc"), M1("sec")); I_c <- cov_ind(M1("q"), M1("se_c")); I_b <- M1("boot")
chk("mechanism cover_sr08", colMeans(I_sr), X$cover_sr08); chk("mechanism cover_clus", colMeans(I_cl, na.rm = TRUE), X$cover_clus)
chk("mechanism cover_boot", colMeans(I_b, na.rm = TRUE), X$cover_boot); okc <- !is.na(X$cover_c); chk("mechanism cover_c", colMeans(I_c[, okc], na.rm = TRUE), X$cover_c[okc])
Dp <- M1("plug") - M0("plug"); Vt <- M1("V"); chk("mechanism var_ratio", apply(Dp, 2, var) / colMeans(Vt), X$var_ratio)
t3 <- which(X$rho == 0); g3k <- unique(X[t3, c("tau2", "NT", "n")])
for (i in seq_len(nrow(g3k))) { w <- t3[X$tau2[t3] == g3k$tau2[i] & X$NT[t3] == g3k$NT[i] & X$n[t3] == g3k$n[i]]; kk <- as.list(g3k[i, ])
  put(c(list(item = "t3", est = "sr08", stat = "var_ratio"), kk), cellVR(Dp[, w, drop = FALSE], Vt[, w, drop = FALSE]))
  put(c(list(item = "t3", est = "sr08", stat = "cover"), kk), cellU(I_sr[, w])); put(c(list(item = "t3", est = "clus", stat = "cover"), kk), cellU(I_cl[, w]))
  put(c(list(item = "t3", est = "boot", stat = "cover"), kk), cellU(I_b[, w]))
  if (!anyNA(X$cover_c[w])) put(c(list(item = "t3", est = "se_c", stat = "cover"), kk), cellU(I_c[, w])) }
f4 <- which(X$rho == .5); stopifnot(length(f4) == 108)
for (tt in sort(unique(X$tau2[f4]))) for (s in c(.5, 1, 1.5)) { w <- f4[X$tau2[f4] == tt & X$s2t[f4] == s]
  put(list(item = "fig4a", est = "sr08", stat = "bias", tau2 = tt, s2t = s), cellU(dq_all[, w])) }
## Figure 3C: school_size, tau2 = .25 and 1, Rubin's rules and the C1-reuse SE
for (tt in c(.25, 1)) { w <- which(X$stage == "school_size" & X$rho == 0 & X$tau2 == tt)
  put(list(item = "fig3c", est = "rubin", stat = "cover", group = fp(tt, 2) |> sub(pattern = "\\.?0+$", replacement = "") ), cellU(I_sr[, w]))
  put(list(item = "fig3c", est = "se_c", stat = "cover", group = fp(tt, 2) |> sub(pattern = "\\.?0+$", replacement = "")), cellU(I_c[, w])) }
rm(R1, R0)

## 4. C1-reuse runs (no offsets): exact twins and inexact twins (jit .2, .5), R = 2000 ---------------------------------
C1 <- paste0(RES, "c1_reuse"); c1 <- read.csv(paste0(C1, "/summary.csv")); CI <- paste0(RES, "c1_reuse_inexact"); ci <- read.csv(paste0(CI, "/summary.csv"))
cr <- function(files) { r <- lapply(files, function(f) { x <- readRDS(f)$reps; stopifnot(identical(as.integer(x$rep), seq_len(nrow(x)))); x })
  list(a = sapply(r, function(x) cov_ind(x$q_a, x$se_a)), c = sapply(r, function(x) cov_ind(x$q_a, x$se_c))) }
G <- list(list("0", sprintf("%s/reps/design_%05d.rds", C1, c1$id), c1$cover_a, c1$cover_c))
for (j in c(.2, .5)) { d <- ci[ci$jit == j, ]; G[[length(G) + 1]] <- list(paste0("0, jit ", sub("^0", "", j)), sprintf("%s/reps/design_%05d_j%03d.rds", CI, d$id, round(100 * j)), d$cover_a, d$cover_c) }
for (gg in G) { I <- cr(gg[[2]]); chk(paste("c1", gg[[1]], "a"), colMeans(I$a), gg[[3]]); chk(paste("c1", gg[[1]], "c"), colMeans(I$c), gg[[4]])
  put(list(item = "fig3c", est = "rubin", stat = "cover", group = gg[[1]]), cellU(I$a)); put(list(item = "fig3c", est = "se_c", stat = "cover", group = gg[[1]]), cellU(I$c)) }

## 5. Main grid with school confounding (rho_xz = .5), 500 replications -------------------------------------------------
V5 <- paste0(RES, "confounding"); G5 <- readRDS(paste0(V5, "/meta.rds"))$grid
bs <- read.csv(paste0(RES, "confounding/by_setting.csv")); bt <- read.csv(paste0(RES, "confounding/by_s2t_ratio.csv")); bt <- bt[bt$table == "s2t", ]
e5 <- list(sr08 = c("q_sr08", "se_sr08", NA), clus = c("q_clus", "se_clus", NA), sr08_x = c("q_sr08x", "se_sr08x", "d1_hat_sr08x"),
           sr08_xm = c("q_sr08xm", "se_sr08xm", "d1_hat_sr08xm"), clus_x = c("q_clusx", "se_clusx", "d1_hat_clusx"),
           clus_xm = c("q_clusxm", "se_clusxm", "d1_hat_clusxm"), local = c("q_local", NA, NA))
cols5 <- unique(na.omit(unlist(e5))); Q5 <- grab(sprintf("%s/reps/setting_%05d.rds", V5, seq_len(nrow(G5))), cols5)
for (w in c(TRUE, FALSE)) for (s in c(.5, 1, 1.5)) { ii <- which(G5$within == w & G5$s2t == s); stopifnot(length(ii) == 144)
  for (e in names(e5)) { v <- e5[[e]]; b0 <- bt[bt$within == w & bt$est == e & bt$level == s, ]; stopifnot(nrow(b0) == 1)
    res <- cellU(Q5[[v[1]]][, ii]); chk(paste("v5 bias", w, e, s), res$point, b0$bias); put(list(item = "v5", est = e, stat = "bias", within = w, s2t = s), res)
    if (!is.na(v[2])) { res <- cellU(cov_ind(Q5[[v[1]]][, ii], Q5[[v[2]]][, ii]))
      chk(paste("v5 cover", w, e, s), res$point, mean(bs$cover[bs$est == e & bs$id %in% ii])); put(list(item = "v5", est = e, stat = "cover", within = w, s2t = s), res) }
    if (!is.na(v[3])) { res <- cellU(sweep(Q5[[v[3]]][, ii], 2, G5$d1[ii]))
      chk(paste("v5 gamma", w, e, s), res$point, b0$slope_err); put(list(item = "v5", est = e, stat = "gamma", within = w, s2t = s), res) } } }
## Figure 4C: the 48 pooled settings of the offset-gap decomposition
pg <- read.csv(paste0(SR, "checks/pooled_gap.csv")); res <- cellU(Q5[["q_local"]][, pg$id]); chk("pooled48", res$point, mean(pg$bias_local))
put(list(item = "pooled48", est = "local", stat = "bias"), res)

## write --------------------------------------------------------------------------------------------------------------------
keys <- c("item", "est", "stat", "within", "d1", "dq", "tau2", "NT", "n", "s2t", "group")
O <- do.call(rbind, lapply(out, function(d) { for (k in setdiff(keys, names(d))) d[[k]] <- NA; d[c(keys, "point", "mcse_old", "mcse_exact", "settings", "R")] }))
O$times <- O$mcse_exact / O$mcse_old
write.csv(O, paste0(OUTR, "exact_mcse.csv"), row.names = FALSE)
options(width = 200)
cat("checks: largest |recomputed point - saved point| =", signif(max(gap), 2), "over", length(gap), "checks\n")
print(aggregate(times ~ item + stat, O, function(x) round(range(x), 2)))
cat("rows", nrow(O), " seconds", round(proc.time()[["elapsed"]] - t0), "\n")
