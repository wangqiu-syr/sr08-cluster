# The Mundlak term in the sr08-cluster simulation: model, math and code

*Justifies* the Mundlak term θM_g of the clustered d (report Sections 2.4 and 3.3, Equation 10 and Table 4), read from R/sr08_cluster.R, lines 165–235, where θ is called lam (lam7, lam8).

## 1. Where the term enters

The Mundlak term enters **only the d model**, which is fitted on the d sample (C1:C2). The matching and the outcome are unchanged. The d sample has two rows per matched C1 student c:
- the C1 row: x_c, D = 0, group g = local school k(c);
- its exact C2 twin's row: the same x_c, D = 1, group g = non-local school j.

So every group holds only C1 rows (D_g = 0) or only C2 rows (D_g = 1), and D is a group-level variable.

**The Mundlak covariate**, one value per group:
- M_g = x̄_g − x̄_C1 for a local school, and M_g = 0 for a non-local school.
- x̄_g is the mean x of the **matched** C1 students in school g, not of all its students.
- x̄_C1 is the mean x over all matched C1 students, which centres M over the C1 rows.

In the code, M_g is `XM`.

## 2. The d model in two-level form

**Notation.**
- i is a treated student, in the treated group T (N_T students).
- c(i) is its local match, a C1 student.
- t(i) is the exact C2 twin of a treated student with no local match. So x_t(i) = x_i, and Y_t(i) is the twin's outcome.
- c is a row of the d sample: a matched C1 student, or that student's C2 twin (same x_c).
- x̄_T is the mean x over all N_T treated students (code `xbar_t <- mean(xt)`). It is one constant per replication, not a group mean.

Level 1, d-sample row c in group g:

  Y_cg = π_0g + π_1g (x_cg − x̄_T) + e_cg,  e_cg ~ N(0, σ²)

Level 2, group g:

  π_0g = γ_00 + d_0 D_g + θ M_g + u_g,  u_g ~ N(0, τ²_u)
  π_1g = γ_10 + d_1 D_g

The combined form is the one the code fits:

  Y_cg = γ_00 + γ_10 (x_cg − x̄_T) + d_0 D_g + d_1 D_g (x_cg − x̄_T) + θ M_g + u_g + e_cg

The two Mundlak estimators:
- **Covariate-varying d + Mundlak** (code `sr08xm`, estimator 7): u_g ≡ 0, fitted by OLS.
- **Clustered + D × x + Mundlak** (code `clusxm`, estimator 8): u_g random, fitted by REML with lme4.

The estimate of the d function is d̂(x) = d̂_0 + d̂_1 (x − x̄_T), so d̂_1 estimates δ₁, and γ = E(d̂_1) − δ₁.

**Why x̄_T, and how this relates to SR08**
- The true C2 surface is f(x) + δ₀ + δ₁x, uncentred (code `mu_y`: f(x) + (d0 + d1·x)·D). f is the same for T, C1 and C2. Only C2 gets d(x).
- SR08's d model is Y ~ x + D: one slope for C1 and C2, and a constant d. With no D × x term, shifting x by a constant changes only the intercept, so d̂ is the same with or without centring.
- With D × x, the D coefficient is d at x = the centring point. Centring at x̄_T makes d_0 the C2 − C1 difference at the treated mean, the population the ATT is about. Uncentred, d_0 would be the difference at x = 0.
- It is a reparametrization: d_0 + d_1(x − x̄_T) = (d_0 − d_1 x̄_T) + d_1 x. The fitted d̂(x_i), the slope d̂_1 and γ are the same either way. The J draws of d̂(x_i) have the same distribution, but not the same values draw by draw, because the Cholesky factor changes.
- It is grand-constant centring, not group-mean centring, so the Mundlak form is unchanged. Mundlak's model uses x and x̄_g; subtracting one constant from both changes only γ_00.
  - The coefficient of x is still the within-school slope.
  - θ is the contextual effect among C1 schools (between slope minus within slope).
  - The equivalent within–between form would use x_cg − x̄_g and x̄_g. It gives the same within slope.
- Any constant would do. x̄_T over all treated students is what the code uses. x̄ over the T:C2 students, where d is applied, would give d_0 = the mean imputed difference.

## 3. Why the term removes the slope error

The data-generating model at level 1 is Y_ik = f(x_ik) + ζ_k + e_ik for C1, where
- x_ik = μ_C1 + σ_C1 (√ICC_x b_k + √(1 − ICC_x) z_ik), and
- ζ_k = τ (ρ_xζ b_k + √(1 − ρ²_xζ) v_k) at level 2.

**Without M_g.** ζ_k is correlated with x through b_k: Cov(x, ζ_k) = σ_C1 √ICC_x τ ρ_xζ. So the C1 slope picks up about τρ_xζ √ICC_x / σ_C1. The C2 slope does not, because ζ_j is independent of x. Hence d̂_1 = C2 slope − C1 slope has γ ≈ −τρ_xζ √ICC_x / σ_C1 (Equation 10 of the report).

**With M_g.** The model is fully interacted in D, and M_g is 0 on the C2 rows. So the C1 parameters (γ_00, γ_10, θ) come from the C1 rows alone, and the C2 parameters from the C2 rows alone (they share only σ² and τ²_u).
- Among the C1 rows, regressing on x and on its group mean x̄_g makes the coefficient of x the within-school slope (Mundlak, 1978). By Frisch–Waugh–Lovell it uses only x_cg − x̄_g.
- ζ_k is constant within a school, so Cov(x_cg − x̄_g, ζ_k) = 0. The C1 slope no longer picks up ζ_k.
- The same holds for the REML fit (u_g random). The C1 and C2 rows are in different groups, so the GLS is block-diagonal between them, and with x̄_g included the random-intercept slope equals the within slope.
- θ M_g takes up the part of ζ_k that tracks the school's x level. In the data-generating model, E(ζ_k | b_k) = τρ_xζ b_k, and x̄_g estimates μ_C1 + σ_C1 √ICC_x b_k with error.

**What is left.** d̂_1 − δ₁ = β_pooled(f) − β_within(f) + mean-zero noise. Here β_pooled is the C2 rows' pooled slope of f and β_within is the C1 rows' within-school slope of f, over the same matched x.
- With a linear f (a = 0) both are 1, so γ = 0.
- With f = exp(ax), a = ±1, they differ. Without noise this gives γ = −.008, +.014 and +.027 at σ²_T = .5, 1 and 1.5 (followup/report.md, Section 2).
- The term does **not** touch the offset term (Equation 9). That term comes from the matching weights, not from the d model.

## 4. How the fitted model is used (imputation and Rubin's rules)

A treated student i in school k without a local match gets its C2 twin t(i), in non-local school j. For draws m = 1, …, J (J = 50):

- **Covariate-varying d + Mundlak** (OLS). Draw σ²^(m) = (n − p) s² / χ²_{n−p}, then (d_0, d_1)^(m) ~ N((d̂_0, d̂_1), V σ²^(m)). Then
  Ŷ_i(0)^(m) = Y_t(i) − [d_0^(m) + d_1^(m) (x_i − x̄_T)].
- **Clustered + D × x + Mundlak** (REML). Draw (d_0, d_1)^(m) ~ N((d̂_0, d̂_1), V̂). Then
  Ŷ_i(0)^(m) = Y_t(i) − û_j + (û_k + θ̂ M_k) − [d_0^(m) + d_1^(m) (x_i − x̄_T)].
  - This removes the twin's non-local offset and adds back the treated school's full local offset: its BLUP plus θ̂ M_k.
  - If school k has no matched C1 student, or its BLUP is missing, the added offset is 0.
  - If lmer fails, the estimator falls back to the OLS version.

A treated student with a local match keeps Ŷ_i(0) = Y_c(i). Then
- Q^(m) = mean_i [Y_i − Ŷ_i(0)^(m)] and U^(m) = var_i[Y_i − Ŷ_i(0)^(m)] / N_T;
- q = mean_m Q^(m), and T = Ū + (1 + 1/J) B with B = var_m Q^(m).

θ̂ M_k enters the imputed outcome only in the clustered version, through the added offset. In both versions the term acts mainly through d̂_1, the slope.

## 5. The R code (condensed from sr08_cluster.R, lines 168 and 209–233; error handling and fallbacks left out)

```r
## d sample: x12 = c(xc[kc], xc[kc]); D12 = rep(0:1, each = nk); y12 = outcomes; xbar_t = mean(xt)
## xc12 = x12 - xbar_t; DX = D12 * xc12                                   (line 168)
sk1 <- skc[kc]                                   # school of each matched C1 student
mk  <- tapply(xc[kc], sk1, mean)                 # x-bar_g: mean x of matched C1 students, per school
cm  <- mean(mk[as.character(sk1)])               # x-bar_C1: centring over the C1 rows
XM  <- c(unname(mk[as.character(sk1)]) - cm,     # M_g on the C1 rows
         rep(0, nk))                             # 0 on the C2 rows

## Estimator 7, covariate-varying d + Mundlak (OLS)
fm <- lm(y12 ~ xc12 + D12 + DX + XM)             # gamma_00, gamma_10, d_0, d_1, theta (code: lam)
bm <- coef(fm)[c("D12", "DX")]                   # (d0-hat, d1-hat)
s2m <- sum(resid(fm)^2) / (n12 - km); Vm <- summary(fm)$cov.unscaled[c("D12", "DX"), c("D12", "DX")]
r7 <- mi_x(function() { sig2 <- (n12 - km) * s2m / rchisq(1, n12 - km)
                        draw2(bm, Vm * sig2) }, y2t)          # J draws, Rubin's rules

## Estimator 8, clustered + D x x + Mundlak (REML)
datm <- data.frame(y = y12, xc = xc12, D = D12, DX = DX, XM = XM,
                   g = factor(c(paste0("L", skc[kc]), paste0("N", sch2[seq_len(nk)]))))
f8 <- lme4::lmer(y ~ xc + D + DX + XM + (1 | g), data = datm, REML = TRUE)
b8 <- lme4::fixef(f8)[c("D", "DX")]; lam8 <- lme4::fixef(f8)[["XM"]]
V8 <- as.matrix(vcov(f8))[c("D", "DX"), c("D", "DX")]
rv8 <- setNames(lme4::ranef(f8)$g[[1]], rownames(lme4::ranef(f8)$g))
kt  <- as.character(skt[!has1])                                       # treated schools needing C2
vk8 <- unname(rv8[paste0("L", kt)]) + lam8 * (unname(mk[kt]) - cm)    # u_k-hat + theta-hat * M_k (code: lam8)
vj8 <- unname(rv8[paste0("N", sch2[nk + seq_len(nu)])])               # u_j-hat of the twin's school
vk8[is.na(vk8)] <- 0; vj8[is.na(vj8)] <- 0
r8 <- mi_x(function() draw2(b8, V8), y2t - vj8 + vk8)                 # J draws, Rubin's rules
```

`mi_x` (lines 170–173) carries out Section 4. For each draw b = (d_0, d_1), it sets y0 = c(yc1[kc], y2 − (b[1] + b[2] · (x_i − x̄_T))), computes Q and U, and returns q and √T. The Mundlak estimators run only when the grid has `mundlak = TRUE`, as in the confounding grid (lines 352–354: ρ_xζ = .5, 864 cells). They use their own random stream (st3), so estimators 1–6 are unchanged.
