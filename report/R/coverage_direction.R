# coverage_direction.R: coverage of Rubin's rules with the constant d by tau2 in the paired mechanism settings
# (rho = 0, rho_phi_zeta = 0), including the tau2 = 0 baselines, and the condition c/v > r0^2 under which
# coverage rises with tau2
# (math: math/coverage_direction_math.md). True effect 0, so a replication covers if |q| <= 1.96 SE.
# Reads saved results only; writes report/results/coverage_by_tau2.csv and report/results/coverage_direction.csv.
root <- "results/mechanism"
outd <- "report/results"
rd <- function(st, id) readRDS(file.path(root, st, "reps", sprintf("setting_%05d.rds", id)))$reps
G <- list(); S <- list(); runs <- c("offsets", "tau1_c2share", "school_size")
for (st in runs) {
  g <- readRDS(file.path(root, st, "meta.rds"))$grid
  rpi <- if (!is.null(g$r_pi)) g$r_pi else rep(0, nrow(g)); key <- if (!is.null(g$pair)) g$pair else g$cell
  ok <- g$rho == 0 & rpi == 0
  ## coverage by tau2 (baselines included); group MCSE from the per-replication mean over the group's settings
  grp <- split(which(ok), paste(g$n, g$M, g$tau2)[ok])
  for (ix in grp) {
    I <- sapply(ix, function(i) { r <- rd(st, i); as.numeric(abs(r$q_sr08) <= 1.96 * r$se_sr08) })
    G[[length(G) + 1]] <- data.frame(run = st, N_T = g$Nt[ix[1]], n = g$n[ix[1]], J = g$M[ix[1]], tau2 = g$tau2[ix[1]],
      settings = length(ix), coverage = mean(I), mcse = sd(rowMeans(I)) / sqrt(nrow(I)))
  }
  ## per paired setting: r0^2, c/v and the coverage change
  for (i1 in which(ok & g$tau2 > 0)) {
    i0 <- which(key == key[i1] & g$tau2 == 0 & ok); R0 <- rd(st, i0); R1 <- rd(st, i1)
    I0 <- abs(R0$q_sr08) <= 1.96 * R0$se_sr08; I1 <- abs(R1$q_sr08) <= 1.96 * R1$se_sr08
    D <- R1$se_sr08^2 - R0$se_sr08^2; V0 <- var(R0$q_sr08); Vt <- mean(R1$V_true)
    r0sq <- mean(R0$se_sr08^2) / V0; r1p <- (mean(R0$se_sr08^2) + mean(D)) / (V0 + Vt)
    S[[length(S) + 1]] <- data.frame(r0sq = r0sq, cv = mean(D) / Vt, r1sq_obs = mean(R1$se_sr08^2) / var(R1$q_sr08), r1sq_pred = r1p,
      dcov = mean(I1) - mean(I0), z = (mean(I1) - mean(I0)) / (sd(I1 - I0) / sqrt(length(I0))),
      dcov_pred = 2 * pnorm(1.96 * sqrt(r1p)) - 2 * pnorm(1.96 * sqrt(r0sq)))
  }
}
G <- do.call(rbind, G); S <- do.call(rbind, S); S$up <- S$cv > S$r0sq
write.csv(G[order(match(G$run, runs), G$J, G$n, G$tau2), ], file.path(outd, "coverage_by_tau2.csv"), row.names = FALSE)
v <- c(settings = nrow(S), condition_holds = sum(S$up), cov_higher = sum(S$dcov > 0), cov_lower = sum(S$dcov < 0),
  higher_2mcse = sum(S$z > 2), lower_2mcse = sum(S$z < -2), lower_2mcse_where_condition_fails = sum(S$z < -2 & !S$up),
  mean_dcov_obs = mean(S$dcov), mean_dcov_pred = mean(S$dcov_pred), cor_dcov = cor(S$dcov, S$dcov_pred),
  mean_dcov_pred_fails = mean(S$dcov_pred[!S$up]), mean_dcov_obs_fails = mean(S$dcov[!S$up]),
  cor_r2 = cor(S$r1sq_obs, S$r1sq_pred), mae_r2 = mean(abs(S$r1sq_obs - S$r1sq_pred)),
  r0sq_min = min(S$r0sq), r0sq_max = max(S$r0sq), cv_min = min(S$cv), cv_max = max(S$cv),
  cov_tau0_min = min(G$coverage[G$tau2 == 0]), cov_tau0_max = max(G$coverage[G$tau2 == 0]))
write.csv(data.frame(what = names(v), value = unname(v)), file.path(outd, "coverage_direction.csv"), row.names = FALSE)
print(data.frame(what = names(v), value = round(unname(v), 4)), row.names = FALSE)
