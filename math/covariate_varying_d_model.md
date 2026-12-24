# The covariate-varying d in the sr08-cluster simulation: model, math and code

*Justifies* the covariate-varying d of the report (estimators 5 and 6), read from R/sr08_cluster.R, lines 88–118 and 163–200. Notation as in mundlak_model.md, Section 2; m = 1, …, 50 counts the draws of d̂ (the code calls it J).

**Notation**
- i is a treated student in T (N_T students). c(i) is its C1 match, and t(i) is its exact C2 twin when it has no local match. So x_t(i) = x_i.
- c is a row of the d sample: a matched C1 student, or its C2 twin (same x_c).
- g is a group in the d model: a local school k (C1 rows, D_g = 0) or a non-local school j (C2 rows, D_g = 1).
- x̄_T is the mean x over all N_T treated students, one constant per replication.

## 1. The data-generating model it targets

From mu_y in sr08_appendixB.R and lines 74–101 of sr08_cluster.R:
- T and C1: Y = f(x) + ζ_k + e.
- C2: Y = f(x) + d(x) + ζ_j + e, with d(x) = δ₀ + δ₁x, plus dq·x² in the curved-gap runs.
- f(x) = exp(ax) for a ≠ 0. For a = 0 it is x (linear runs) or the constant 1 (SR08's own a = 0).

So d(x) changes with x whenever δ₁ ≠ 0 (main grid: δ₁ = 0, .5, 1). SR08's estimator models d as a constant.

## 2. The d models, two-level form

Level 1, d-sample row c in group g:

  Y_cg = π_0g + π_1g (x_cg − x̄_T) + e_cg,  e_cg ~ N(0, σ²)

Level 2, group g:

  π_0g = γ_00 + d₀ D_g + u_g,  u_g ~ N(0, τ²_u)
  π_1g = γ_10 + d₁ D_g

Combined: Y_cg = γ_00 + γ_10 (x_cg − x̄_T) + d₀ D_g + d₁ D_g (x_cg − x̄_T) + u_g + e_cg.

The four d models without the Mundlak term (estimators 7–8 add θ M_g; see mundlak_model.md):

| Estimator (code) | d model | Level 2 | Fit |
|---|---|---|---|
| 1, constant d (`sr08`) | Y = β₀ + β₁x + d D + e | π_1g = β₁ for all g (no d₁); u_g ≡ 0 | OLS |
| 2, clustered d (`clus`) | as 1, plus u_g | π_1g = β₁; u_g random | REML |
| 5, covariate-varying d (`sr08x`) | the combined form above, u_g ≡ 0 | π_1g = γ_10 + d₁D_g | OLS |
| 6, clustered + D × x (`clusx`) | the combined form above | π_1g = γ_10 + d₁D_g; u_g random | REML |

The covariate-varying d is the constant d plus one term, D·(x − x̄_T). That term lets the C1 and C2 slopes differ, which is the non-parallel response surfaces of Rubin (1973a). In the single-level study it is the score-varying d (Wang, 2026b). The estimated difference is d̂(x) = d̂₀ + d̂₁(x − x̄_T). Centring at x̄_T only makes d₀ the difference at the treated mean (mundlak_model.md, Section 2).

## 3. Why it removes the extrapolation bias

**Pair differences.** With exact twins, the C1 rows and the C2 rows have the same x values. In estimator 5 the model is fully interacted in D, so the C1 line comes from the C1 rows and the C2 line from the C2 rows, both fitted on the same x. So d̂₀ + d̂₁(x − x̄_T) is exactly the OLS line of the pair differences

  Δ_c = Y_C2,c − Y_C1,c = d(x_c) + (ζ_j − ζ_k) + (e_C2 − e_C1)

on (1, x_c − x̄_T). **f(x) cancels in every pair**, so a curved f does not matter, even though the d model is linear in x.

**Constant d (estimator 1).** With the same x in both groups, the D coefficient is the mean pair difference, d̂ = δ₀ + δ₁ x̄_C1:C2 + noise. It is applied at x_i, so a T:C2 student's imputed control is off by δ₁(x_i − x̄_C1:C2). Averaged over the φN_T treated students in C2, this gives

  bias = −φ δ₁ Δx,  Δx = x̄_T:C2 − x̄_C1:C2  (Equation 3).

The treated students who need C2 are those with no C1 student nearby, mostly at high x, so Δx > 0.

**Covariate-varying d (estimator 5).** When d is linear, E(d̂₀ + d̂₁(x − x̄_T)) = δ₀ + δ₁x at every x. So the imputed control Ŷ_i(0) = Y_t(i) − d̂(x_i) has no extrapolation error, and the bias −φδ₁Δx is removed. Main grid: cell means −0.004 to +0.006, against −0.045 to −0.573 for the constant d (report, Table 2).

**What it does not remove.**
- *A curved gap,* d(x) = δ₀ + δ₁x + dq·x². The line through the pair differences misses the curve. The bias is −φ·dq·r̄, where r̄ is the mean residual of x² over T:C2 from the line fitted over C1:C2. At σ²_T = 1.5 it is worse than the constant d (−0.406 against −0.289).
- *School confounding (ρ_xζ ≠ 0).* Δ_c contains −ζ_k, and ζ_k tracks x through b_k. So the slope of Δ_c on x is off by −Cov(x_c, ζ_k)/Var(x_c) over the matched C1 students. Using all C1 students, this is about −τρ_xζ√ICC_x/σ_C1 (Equation 10). The main grid gives γ = −0.152 at ρ_xζ = .5. The Mundlak term removes this.

**The clustered version (estimator 6).** u_g takes up the school offsets: ζ_k on the C1 groups and ζ_j on the C2 groups. The C1 and C2 rows are in different groups. So, given the variance components, the C1 line comes from a random-intercept GLS on the C1 rows alone. That slope is a weighted mean of the within-school and between-school slopes, so only its between part carries the confounding. This fits its smaller slope error, γ = −0.073 against −0.152. It is a derivation; the weights were not computed.

## 4. Imputation and Rubin's rules

For each draw m = 1, …, 50, and each treated student i without a local match:

- **Estimator 5 (OLS).** Draw σ²^(m) = (n − p)s²/χ²_{n−p}, then (d₀, d₁)^(m) ~ N((d̂₀, d̂₁), V σ²^(m)). Here n = 2n_{C1:C2} rows, p = 4 coefficients, and V is the unscaled covariance. Then
  Ŷ_i(0)^(m) = Y_t(i) − [d₀^(m) + d₁^(m)(x_i − x̄_T)].
- **Estimator 6 (REML).** Draw (d₀, d₁)^(m) ~ N((d̂₀, d̂₁), V̂), with V̂ from lmer and no σ² draw. Then
  Ŷ_i(0)^(m) = Y_t(i) − û_j + û_k − [d₀^(m) + d₁^(m)(x_i − x̄_T)].
  - û_j is the BLUP of the twin's non-local school, and û_k that of the treated student's own school (its C1 group). Each is 0 if that school is not in the d sample.
  - If lmer or its extractors fail, estimator 6 takes estimator 5's result (flag clusx_fallback).

A treated student with a local match keeps Ŷ_i(0) = Y_c(i). Then Q^(m) = mean_i[Y_i − Ŷ_i(0)^(m)], U^(m) = var_i[Y_i − Ŷ_i(0)^(m)]/N_T, q = mean_m Q^(m), and T = Ū + (1 + 1/m)B with B = var_m Q^(m). Estimators 5–6 need at least 4 pairs (n_{C1:C2} > 3), and otherwise return NA.

## 5. The R code (condensed from sr08_cluster.R, lines 88–92, 165–200; error handling left out)

```r
## d sample (lines 88-92): matched C1 students and their exact C2 twins
has1 <- !is.na(m); kc <- m[has1]; nk <- length(kc); nu <- sum(!has1)   # local matches; nu go to C2
x12 <- c(xc[kc], xc[kc]); D12 <- rep(0:1, each = nk)                   # same x on C1 and C2 rows
y12 <- my(x12, D12) + offsets + noise                                   # (line 96)
y2t <- my(xt[!has1], 1) + C2 offset + noise                             # C2 twins of unmatched T

## Centring and the D x x term (line 168)
xbar_t <- mean(xt); xc12 <- x12 - xbar_t; DX <- D12 * xc12; x2t_c <- xt[!has1] - xbar_t

## Draws and Rubin's rules (lines 169-173)
draw2 <- function(m, S) m + drop(t(chol(S)) %*% rnorm(2))              # one draw of (d0, d1)
mi_x <- function(draw, y2) { Q <- U <- numeric(J)
  for (j in seq_len(J)) { b <- draw()
    y0 <- c(yc1[kc], y2 - (b[1] + b[2] * x2t_c))                       # Y_c(i), or Y_t(i) - d(x_i)
    Q[j] <- mean(yt_ord) - mean(y0); U[j] <- var(yt_ord - y0) / length(yt_ord) }
  c(mean(Q), sqrt(mean(U) + (1 + 1 / J) * var(Q))) }                    # q and sqrt(T)

## Estimator 5, covariate-varying d (OLS), lines 176-183
fx <- lm(y12 ~ xc12 + D12 + DX); kx <- length(coef(fx))
bx <- coef(fx)[c("D12", "DX")]                                          # (d0-hat, d1-hat)
s2x <- sum(resid(fx)^2) / (n12 - kx); Vx <- summary(fx)$cov.unscaled[c("D12", "DX"), c("D12", "DX")]
r5 <- mi_x(function() { sig2 <- (n12 - kx) * s2x / rchisq(1, n12 - kx)
                        draw2(bx, Vx * sig2) }, y2t)

## Estimator 6, clustered + D x x (REML), lines 185-198
datx <- data.frame(y = y12, xc = xc12, D = D12, DX = DX,
                   g = factor(c(paste0("L", skc[kc]), paste0("N", sch2[seq_len(nk)]))))
f6  <- lme4::lmer(y ~ xc + D + DX + (1 | g), data = datx, REML = TRUE)
b6  <- lme4::fixef(f6)[c("D", "DX")]; V6 <- as.matrix(vcov(f6))[c("D", "DX"), c("D", "DX")]
rv6 <- setNames(lme4::ranef(f6)$g[[1]], rownames(lme4::ranef(f6)$g))
vk6 <- unname(rv6[paste0("L", skt[!has1])]); vk6[is.na(vk6)] <- 0       # u_k-hat, treated school
vj6 <- unname(rv6[paste0("N", sch2[nk + seq_len(nu)])]); vj6[is.na(vj6)] <- 0   # u_j-hat, twin's school
r6  <- mi_x(function() draw2(b6, V6), y2t - vj6 + vk6)

## For comparison, estimator 1, constant d (lines 105-117)
fit <- lm(y12 ~ x12 + D12)                                              # one slope, uncentred
dhat <- coef(fit)[["D12"]]                                              # = mean pair difference
## each draw: d ~ N(dhat, vD * sig2); y0 = c(yc1[kc], y2t - d)
```

The code also saves the predicted constant-d bias for checking (line 237): `pred_bias = −(nu/Nt) · d1 · (mean(xt[!has1]) − mean(xc[kc]))`. That is −φδ₁Δx, Equation 3.
