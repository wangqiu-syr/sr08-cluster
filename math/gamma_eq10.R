# gamma_eq10.R: run from the repository root; writes math/gamma_eq10_by_s2t.csv.
# Equation 10, gamma = -tau*rho*sqrt(ICC_x)/sigma_C1: its sign and size, against the slope error the
# covariate-varying d actually has. Standalone: it rebuilds the main grid's x, school offsets and
# within-school greedy caliper matching (same rules as sr08_cluster.R, lines 68-88), with its own seed.
# No outcome is needed: with exact twins f(x) and delta_1 cancel in the pair differences, so
# d1_hat - delta_1 = slope(zeta_j on x) - slope(zeta_k on x) + noise, and zeta_j is independent of x.
# gamma (noise-free) = mean over replications of -cov(x_c, zeta_k(c)) / var(x_c), matched C1 students c.

greedy_caliper <- function(xt, xc, caliper) {          # as in sr08_appendixB.R, lines 30-38
  used <- logical(length(xc)); m <- rep(NA_integer_, length(xt))
  for (i in seq_along(xt)) {
    free <- which(!used); if (!length(free)) break
    j <- free[which.min(abs(xc[free] - xt[i]))]
    if (abs(xc[j] - xt[i]) <= caliper) { m[i] <- j; used[j] <- TRUE }
  }
  m
}

one_rep <- function(s2t, ratio, n, Nt = 100, B = 1, icc = .2, tau2 = .25, rho = .5) {
  Nc <- Nt * ratio; K <- Nt / n
  skt <- ceiling(seq_len(Nt) / n); skc <- ceiling(seq_len(Nc) / (ratio * n))
  zb <- rnorm(K); zv <- rnorm(K)
  xt <- B / 2  + sqrt(s2t)     * (sqrt(1 - icc) * rnorm(Nt) + sqrt(icc) * zb[skt])
  xc <- -B / 2 + sqrt(2 - s2t) * (sqrt(1 - icc) * rnorm(Nc) + sqrt(icc) * zb[skc])
  zeta <- sqrt(tau2) * (rho * zb + sqrt(1 - rho^2) * zv)          # zeta_k, one per school
  cal <- 0.2 * sd(xt); m <- rep(NA_integer_, Nt)
  for (k in seq_len(K)) { it <- which(skt == k); ic <- which(skc == k)
    m[it] <- ic[greedy_caliper(xt[it], xc[ic], cal)] }
  kc <- m[!is.na(m)]; x_m <- xc[kc]; z_m <- zeta[skc[kc]]
  c(g_match = -cov(x_m, z_m) / var(x_m),                          # the d model's slope error
    g_allC1 = -cov(xc, zeta[skc]) / var(xc),                      # Equation 10's population
    var_m = var(x_m), cov_m = cov(x_m, z_m), phi = mean(is.na(m)))
}

set.seed(20261221); R <- 1000
grid <- expand.grid(s2t = c(.5, 1, 1.5), ratio = c(2, 5), n = c(10, 20))
res <- do.call(rbind, lapply(seq_len(nrow(grid)), function(r) {
  g <- grid[r, ]; out <- replicate(R, one_rep(g$s2t, g$ratio, g$n))
  data.frame(g, t(rowMeans(out)), mcse_g_match = sd(out["g_match", ]) / sqrt(R))
}))
by_s2t <- aggregate(cbind(g_match, g_allC1, var_m, cov_m, phi, mcse_g_match) ~ s2t, data = res, FUN = mean)
by_s2t$mcse_g_match <- by_s2t$mcse_g_match / 2          # mean of 4 independent cells: sqrt(sum mcse^2)/4, equal MCSEs
by_s2t$eq10 <- -sqrt(.25) * .5 * sqrt(.2) / sqrt(2 - by_s2t$s2t)
by_s2t$table4 <- c(-0.177, -0.145, -0.135)               # observed, report Table 4 (main grid, 500 reps)
print(res, digits = 3); print(by_s2t, digits = 3)
write.csv(by_s2t, file.path("math", "gamma_eq10_by_s2t.csv"), row.names = FALSE)
