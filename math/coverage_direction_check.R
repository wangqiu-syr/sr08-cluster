## Does coverage rise with tau2 setting by setting, and does the condition c/v > r0^2 predict it?
## Reads saved replication files only (results/mechanism/offsets, tau1_c2share and school_size; rho = 0, rho_phi_zeta = 0).
## r0^2 = mean SE^2 / var(q) at tau2 = 0; c/v = mean[SE^2(tau2) - SE^2(0)] / mean V_true (counted over true
## offset variance). The math (coverage_direction_math.md) says coverage rises iff c/v > r0^2.
## Usage, from the repository root:
##   Rscript math/coverage_direction_check.R results/mechanism math/results/coverage_direction_settings.csv
args <- commandArgs(TRUE); root <- args[1]
rd <- function(st, id) readRDS(file.path(root, st, "reps", sprintf("setting_%05d.rds", id)))$reps
S <- list()
for (st in c("offsets", "tau1_c2share", "school_size")) {
  g <- readRDS(file.path(root, st, "meta.rds"))$grid
  rpi <- if (!is.null(g$r_pi)) g$r_pi else rep(0, nrow(g)); key <- if (!is.null(g$pair)) g$pair else g$cell
  for (i1 in which(g$tau2 > 0 & g$rho == 0 & rpi == 0)) {
    i0 <- which(key == key[i1] & g$tau2 == 0 & g$rho == 0 & rpi == 0)
    R0 <- rd(st, i0); R1 <- rd(st, i1); s <- g[i1, ]
    I0 <- abs(R0$q_sr08) <= 1.96 * R0$se_sr08; I1 <- abs(R1$q_sr08) <= 1.96 * R1$se_sr08
    D <- R1$se_sr08^2 - R0$se_sr08^2
    S[[length(S) + 1]] <- data.frame(run = st, n = s$n, J = s$M, tau2 = s$tau2, ratio = s$ratio, s2t = s$s2t,
      icc_x = s$icc_x, cov0 = mean(I0), cov1 = mean(I1), dcov = mean(I1) - mean(I0),
      mcse_d = sd(I1 - I0) / sqrt(length(I0)),
      r0sq = mean(R0$se_sr08^2) / var(R0$q_sr08), cv = mean(D) / mean(R1$V_true),
      off_share = mean(R1$V_true) / (var(R0$q_sr08) + mean(R1$V_true)),
      r1sq_obs = mean(R1$se_sr08^2) / var(R1$q_sr08),
      r1sq_pred = (mean(R0$se_sr08^2) + mean(D)) / (var(R0$q_sr08) + mean(R1$V_true)),
      deff_u = mean((R1$D + R1$D2) / 2, na.rm = TRUE))
  }
}
S <- do.call(rbind, S); S$pred_up <- S$cv > S$r0sq
write.csv(S, args[2], row.names = FALSE)
cat("settings:", nrow(S), "\n")
cat("coverage higher at tau2 > 0:", sum(S$dcov > 0), "; lower:", sum(S$dcov < 0), "; equal:", sum(S$dcov == 0), "\n")
cat("lower by more than 2 MCSE:", sum(S$dcov < -2 * S$mcse_d), "; higher by more than 2 MCSE:", sum(S$dcov > 2 * S$mcse_d), "\n")
cat("condition c/v > r0^2 holds in:", sum(S$pred_up), "of", nrow(S), "\n")
cat("r0^2 range:", round(range(S$r0sq), 3), "; c/v range:", round(range(S$cv), 3), "; deff_u range:", round(range(S$deff_u), 3), "\n")
cat("offset share of var(q) range:", round(range(S$off_share), 3), "\n")
cat("r1^2: observed vs predicted, mean abs gap:", round(mean(abs(S$r1sq_obs - S$r1sq_pred)), 4),
    "; correlation:", round(cor(S$r1sq_obs, S$r1sq_pred), 3), "\n")
cat("\nlowest c/v - r0^2 (closest to the turning point):\n")
print(head(S[order(S$cv - S$r0sq), c("run", "n", "J", "tau2", "ratio", "s2t", "icc_x", "r0sq", "cv", "deff_u", "cov0", "cov1", "dcov", "mcse_d")], 6), row.names = FALSE, digits = 3)
cat("\nby tau2: mean r0^2, c/v, coverage change\n")
print(aggregate(cbind(r0sq, cv, off_share, dcov) ~ tau2, S, mean), digits = 3, row.names = FALSE)
