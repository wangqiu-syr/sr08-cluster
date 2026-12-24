# Check of the pooled-matching bias in the confounding grid: rebuild x, school offsets and the T -> C1 matches
# for a sample of pooled settings (same draws as the confounding grid) and split q_local into its offset gap. Run from the repository root.
# The per-replication offset gap is kept, so the offset gap and the x mismatch get exact MCSEs (mean over the 48 settings
# in each replication, SD over replications / sqrt(R)); writes report/results/pooled48_split.csv. The x mismatch is split into
# its f part (f(x) of matched T minus matched C1) and its noise part, so bias = offset gap + f part + noise is checked per replication.
source("R/sr08_cluster.R")
rng <- cl_rng(2008, 500); grid <- cl_grid_A5()
ids <- which(!grid$within); ids <- ids[seq(1, length(ids), by = 9)]
v5 <- "results/confounding/reps"
one <- function(id) {
  s <- grid[id, ]; Nc <- s$Nt * s$ratio; a0 <- "stuart"
  if (!is.na(s$r2)) { a0 <- "linear"; s$sig2_e <- cl_sig2e(s) }
  saved <- readRDS(sprintf("%s/setting_%05d.rds", v5, id))$reps
  out <- t(sapply(seq_len(rng$reps), function(k) {
    zt <- rng$zt[seq_len(s$Nt), k]; zc <- rng$zc[seq_len(Nc), k]; zb <- rng$zb[, k]; zv <- rng$zv[, k]
    skt <- ceiling(seq_len(s$Nt) / s$n); skc <- ceiling(seq_len(Nc) / (s$ratio * s$n)); K <- max(skt)
    zt <- sqrt(1 - s$icc_x) * zt + sqrt(s$icc_x) * zb[skt]; zc <- sqrt(1 - s$icc_x) * zc + sqrt(s$icc_x) * zb[skc]
    xt <- s$B / 2 + sqrt(s$s2t) * zt; xc <- -s$B / 2 + sqrt(2 - s$s2t) * zc
    v <- sqrt(s$tau2) * (s$rho * zb[seq_len(K)] + sqrt(1 - s$rho^2) * zv[seq_len(K)])
    m <- greedy_caliper(xt, xc, 0.2 * sd(xt)); h <- !is.na(m); kc <- m[h]
    my <- function(x) mu_y(x, s$a, s$d0, s$d1, D = 0, a0 = a0); se <- sqrt(s$sig2_e)
    yt <- my(xt) + v[skt] + se * rng$et[seq_len(s$Nt), k]; yc <- my(xc) + v[skc] + se * rng$ec[seq_len(Nc), k]
    c(q4 = mean(yt[h]) - mean(yc[kc]),
      gap = mean(v[skt[h]]) - mean(v[skc[kc]]),                                  # exact offset gap
      gap_zb = sqrt(s$tau2) * s$rho * (mean(zb[skt[h]]) - mean(zb[skc[kc]])),     # its school-X part
      pred = sqrt(s$tau2) * s$rho * sqrt(s$icc_x) * (mean(zt[h]) - mean(zc[kc])), # E[zb | z] = sqrt(ICC) z
      fx = mean(my(xt[h])) - mean(my(xc[kc])),                                    # f part of the x mismatch
      noise = se * (mean(rng$et[seq_len(s$Nt), k][h]) - mean(rng$ec[seq_len(Nc), k][kc])))   # noise part
  }))
  list(row = data.frame(id = id, s2t = s$s2t, ratio = s$ratio, B = s$B, Nt = s$Nt, n = s$n,
             replay_maxdiff = max(abs(out[, "q4"] - saved$q_local)),
             bias_local = mean(saved$q_local), gap = mean(out[, "gap"]), gap_zb = mean(out[, "gap_zb"]),
             pred = mean(out[, "pred"]), mcse = sd(saved$q_local) / sqrt(nrow(saved))),
       ql = saved$q_local, gap = out[, "gap"], fx = out[, "fx"], noise = out[, "noise"], gzb = out[, "gap_zb"], pred = out[, "pred"])
}
L <- lapply(ids, one)
R <- do.call(rbind, lapply(L, `[[`, "row"))
R$resid <- R$bias_local - R$gap
write.csv(R, "checks/pooled_gap.csv", row.names = FALSE)
cat("settings:", nrow(R), " replay max diff:", signif(max(R$replay_maxdiff), 2), "\n")
print(signif(colMeans(R[c("bias_local", "gap", "gap_zb", "pred", "resid", "mcse")]), 3))
cat("cor(bias_local, gap) =", round(cor(R$bias_local, R$gap), 3), "; cor(gap, pred) =", round(cor(R$gap, R$pred), 3), "\n")
a <- aggregate(cbind(bias_local, gap, pred, resid) ~ s2t + B, R, mean); a[-(1:2)] <- signif(a[-(1:2)], 3); print(a)

## Figure 5D bars with exact MCSEs: replication x setting matrices, mean over the 48 settings per replication
M <- function(nm) sapply(L, `[[`, nm)                               # 500 x 48
Ub <- rowMeans(M("ql")); Ug <- rowMeans(M("gap")); Ux <- Ub - Ug    # bias, offset gap, x mismatch per replication
Uf <- rowMeans(M("fx")); Un <- rowMeans(M("noise")); Uz <- rowMeans(M("gzb")); Up <- rowMeans(M("pred"))
nR <- length(Ub)
cat("max |q_local - (gap + f part + noise)| over all replications and settings:", signif(max(abs(M("ql") - (M("gap") + M("fx") + M("noise")))), 2), "\n")
cat("max |bias - (offset gap + x mismatch)| per replication:", signif(max(abs(Ub - (Ug + Ux))), 2),
    "; max |x mismatch - (f part + noise)|:", signif(max(abs(Ux - (Uf + Un))), 2), "\n")
sp <- data.frame(part = c("bias", "offset gap", "x mismatch", "offset gap through b_k", "approximation", "approximation minus offset gap"),
                 value = c(mean(Ub), mean(Ug), mean(Ux), mean(Uz), mean(Up), mean(Up - Ug)),
                 mcse = c(sd(Ub), sd(Ug), sd(Ux), sd(Uz), sd(Up), sd(Up - Ug)) / sqrt(nR), settings = nrow(R), R = nR)
stopifnot(abs(sp$value[1] - mean(R$bias_local)) < 1e-12, abs(sp$value[2] - mean(R$gap)) < 1e-12,
          abs(sp$value[4] - mean(R$gap_zb)) < 1e-12, abs(sp$value[5] - mean(R$pred)) < 1e-12)
write.csv(sp, "report/results/pooled48_split.csv", row.names = FALSE)
print(sp, digits = 4)
cat("f part:", signif(mean(Uf), 4), "(MCSE", signif(sd(Uf) / sqrt(nR), 3), ");  noise part:", signif(mean(Un), 4), "(MCSE", signif(sd(Un) / sqrt(nR), 3), ")\n")
cat("cor over replications: bias with offset gap", round(cor(Ub, Ug), 3), "; offset gap with x mismatch", round(cor(Ug, Ux), 3), "\n")
