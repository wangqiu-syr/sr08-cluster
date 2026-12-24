# cov_x_zeta_check.R
# Checks Cov(x, zeta_k) = sigma_C1 * sqrt(ICC_x) * tau * rho for C1 students, and its parts, in one
# large population (many schools). Standalone, own seed; no file is written.
set.seed(20261221); K <- 2e5; n <- 10; icc <- .2; tau <- .5; rho <- .5; B <- 1
k <- rep(seq_len(K), each = n)                                     # school of each C1 student
out <- sapply(c(.5, 1, 1.5), function(s2t) {
  sC1 <- sqrt(2 - s2t); b <- rnorm(K); v <- rnorm(K); z <- rnorm(K * n)
  school_part <- sC1 * sqrt(icc) * b[k]                            # between-school part of x
  within_part <- sC1 * sqrt(1 - icc) * z                           # within-school part of x
  x <- -B / 2 + school_part + within_part
  zeta <- tau * (rho * b + sqrt(1 - rho^2) * v)                    # zeta_k
  c(s2t = s2t,
    var_x = var(x), var_x_formula = sC1^2,
    icc_x_obs = var(tapply(x, k, mean) - mean(x)) / var(x),       # ~ ICC_x + (1 - ICC_x)/n
    cov = cov(x, zeta[k]), cov_formula = sC1 * sqrt(icc) * tau * rho,
    cov_school_part = cov(school_part, zeta[k]), cov_within_part = cov(within_part, zeta[k]),
    cor = cor(x, zeta[k]), cor_formula = rho * sqrt(icc),
    slope = cov(x, zeta[k]) / var(x), slope_formula = tau * rho * sqrt(icc) / sC1)
})
print(round(out, 4))
