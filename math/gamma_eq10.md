# Equation 10: γ = −τρ_xζ√ICC_x/σ_C1, its sign and its size

*Justifies* Equation 10, its sign and its size. Checks: gamma_eq10.R (standalone, own seed, 1,000 replications per setting, about 7 s; results in gamma_eq10_by_s2t.csv) and cov_x_zeta_check.R. Notation as in covariate_varying_d_model.md.

## 1. Where γ comes from

**The covariate-varying d is the line through the pair differences.** With exact twins, each matched C1 student c and its C2 twin have the same x_c. So d̂₀ + d̂₁(x − x̄_T) is the least-squares line of

  Δ_c = Y_C2 − Y_C1 = (δ₀ + δ₁x_c) + (ζ_j − ζ_k) + (e_C2 − e_C1)

on x_c (covariate_varying_d_model.md, Section 3). f(x) cancels. So

  d̂₁ = δ₁ + slope(ζ_j on x_c) − slope(ζ_k on x_c) + slope(noise on x_c).

The twin's school j is drawn at random, so ζ_j is independent of x. The noise has mean 0. Hence

  **γ = E(d̂₁) − δ₁ = −E[ Cov(x_c, ζ_k) / Var(x_c) ],  over the matched C1 students c.**  (10a)

**The population value (Equation 10).** For a C1 student in school k, from the data-generating model:
- x = μ_C1 + σ_C1 (√ICC_x b_k + √(1 − ICC_x) z), with b_k, z ~ N(0, 1);
- ζ_k = τ (ρ_xζ b_k + √(1 − ρ²_xζ) v_k).

The only shared term is b_k, so

  Cov(x, ζ_k) = σ_C1 √ICC_x · τρ_xζ,  Var(x) = σ²_C1,

  γ = −σ_C1 √ICC_x τρ_xζ / σ²_C1 = **−τρ_xζ √ICC_x / σ_C1.**  (10)

Equation 10 is (10a) taken over **all** C1 students, with many schools.

## 2. Sign

- γ has the sign of −ρ_xζ: negative when the offsets are higher in schools with higher x.
  - In such schools both x and ζ_k are higher, so the C1 outcomes rise with x faster than f(x) does, and the C1 slope is too steep.
  - The C2 slope is not affected. So d̂₁ = (C2 slope) − (C1 slope) is too small.
- It does **not** depend on the sign of σ²_T − 1. That is the difference from the offset term (Equation 9).
- It is 0 when ρ_xζ = 0, τ = 0 or ICC_x = 0.
- Every value below is negative, as predicted, at all three σ²_T.

## 3. Size

At the main grid's confounding design (τ² = .25, ρ_xζ = .5, ICC_x = .2), τρ_xζ√ICC_x = .5 × .5 × .447 = .112.

| σ²_T | σ²_C1 = 2 − σ²_T | Eq. 10, all C1, many schools | (10a), all C1, one sample | (10a), matched C1 (what the d model sees) | Observed, report Table 4 (MCSE) |
|---|---|---|---|---|---|
| .5 | 1.5 | −.091 | −.076 | −.151 (.002) | −.177 (.017) |
| 1 | 1 | −.112 | −.096 | −.131 (.002) | −.145 (.009) |
| 1.5 | .5 | −.158 | −.134 | −.130 (.002) | −.135 (.007) |

The middle columns are means over N_C1/N_T = 2, 5 and n = 10, 20 with equal weight, as in Table 4. Within-school matching, N_T = 100.

**What the table shows**
1. **Matched C1 against the observed γ.** (10a) over the matched C1 students is within 1.5 MCSE of the observed γ at every σ²_T (z = −1.5, −1.5 and −0.7). With exact twins, f and δ₁ cancel, so this is the whole slope error of the covariate-varying d.
2. **Equation 10 gives the sign and the order of size (about −.1), but not the size or its trend in σ²_T.** It grows in size with σ²_T (−.091 to −.158), while the observed γ shrinks (−.177 to −.135). Two things move it:
   - **Few schools.** Within one sample, the covariance of x and ζ_k is taken over K = 5 or 10 schools, which multiplies it by about (K − 1)/K (.85 on average). Hence the "one sample" column.
   - **Matching.** The d model sees only the matched C1 students. Their x follows the treated students' x, not the C1 spread.
     - At σ²_T = .5, matching cuts Var(x) from 1.5 to .47, but Cov(x, ζ_k) only from .137 to .076, so the slope roughly doubles.
     - At σ²_T = 1.5 the matched Var(x) (.63) and Cov (.086) are close to the population values (.5 and .079).
3. **Practical reading.** Use Equation 10 for the sign and for which factors matter: τ, ρ_xζ, √ICC_x, and the spread of the controls. Use (10a) over the matched controls for the size.

**Effect on the ATT.** The slope error enters the bias as +φγΔx (report, Appendix B). The imputed d at x_i is off by about γ(x_i − x̄_C1:C2), and a share φ of the treated students is imputed. With γ < 0 and Δx > 0, this adds a negative bias. The Mundlak term removes γ (mundlak_model.md).

## 4. R code

Equation 10 itself:
```r
gamma_eq10 <- function(tau2, rho, icc, s2t) -sqrt(tau2) * rho * sqrt(icc) / sqrt(2 - s2t)
gamma_eq10(.25, .5, .2, c(.5, 1, 1.5))      # -0.0913 -0.1118 -0.1581
```

(10a) in one replication (gamma_eq10.R, condensed). x and ζ_k are built as in sr08_cluster.R, lines 68–88, with within-school greedy caliper matching:
```r
zb <- rnorm(K); zv <- rnorm(K)                                         # b_k and v_k
xt <- B/2  + sqrt(s2t)     * (sqrt(1 - icc) * rnorm(Nt) + sqrt(icc) * zb[skt])
xc <- -B/2 + sqrt(2 - s2t) * (sqrt(1 - icc) * rnorm(Nc) + sqrt(icc) * zb[skc])
zeta <- sqrt(tau2) * (rho * zb + sqrt(1 - rho^2) * zv)                 # zeta_k
for (k in seq_len(K)) { it <- which(skt == k); ic <- which(skc == k)   # within-school matching
  m[it] <- ic[greedy_caliper(xt[it], xc[ic], 0.2 * sd(xt))] }
kc <- m[!is.na(m)]                                                     # matched C1 students
g_match <- -cov(xc[kc], zeta[skc[kc]]) / var(xc[kc])                  # (10a): the d model's slope error
g_allC1 <- -cov(xc, zeta[skc]) / var(xc)                               # Equation 10's population, one sample
```

## 5. In detail: Cov(x, ζ_k) = σ_C1 √ICC_x τ ρ_xζ, and how ICC_x enters

The check is cov_x_zeta_check.R: 200,000 schools of 10 C1 students each, own seed, a few seconds, no file written.

**Step 1. The covariate has a school part and a within-school part.** For C1 student i in school k (sr08_cluster.R, lines 70–74):

  x_ik = μ_C1 + σ_C1 √ICC_x b_k + σ_C1 √(1 − ICC_x) z_ik,  with b_k, z_ik ~ N(0, 1), independent.

- The school part is σ_C1 √ICC_x b_k, one value per school, with variance σ²_C1 ICC_x.
- The within-school part is σ_C1 √(1 − ICC_x) z_ik, with variance σ²_C1 (1 − ICC_x).
- They add to Var(x) = σ²_C1, and the school part's share is ICC_x. That is the definition of ICC_x.
- **So √ICC_x is the school part's share of the SD of x, in units of σ_C1.** The school part has SD σ_C1 √ICC_x.

**Step 2. The offset is a school-level variable tied to b_k** (line 77):

  ζ_k = τ (ρ_xζ b_k + √(1 − ρ²_xζ) v_k),  with v_k ~ N(0, 1), independent of b_k and z.

- Var(ζ_k) = τ²(ρ²_xζ + 1 − ρ²_xζ) = τ², and Corr(ζ_k, b_k) = ρ_xζ.
- **So ρ_xζ is a school-level correlation, between the school part of x and the offset.** It is not the student-level correlation.

**Step 3. Expand the covariance.** Covariance is bilinear, and only pairs of terms that share a random variable contribute:

  Cov(x_ik, ζ_k) = Cov(σ_C1√ICC_x b_k + σ_C1√(1 − ICC_x) z_ik,  τρ_xζ b_k + τ√(1 − ρ²_xζ) v_k)
  = σ_C1√ICC_x · τρ_xζ · Var(b_k)  [b_k with b_k]
  + σ_C1√ICC_x · τ√(1 − ρ²_xζ) · Cov(b_k, v_k)  [= 0]
  + σ_C1√(1 − ICC_x) · τρ_xζ · Cov(z_ik, b_k)  [= 0]
  + σ_C1√(1 − ICC_x) · τ√(1 − ρ²_xζ) · Cov(z_ik, v_k)  [= 0]
  = **σ_C1 √ICC_x · τ ρ_xζ.**

**Step 4. The same result, by the law of total covariance**, which shows why only ICC_x enters:

  Cov(x, ζ_k) = E[ Cov(x, ζ_k | school k) ] + Cov( E[x | k], E[ζ_k | k] ).

- **Within a school, ζ_k is a constant**, so Cov(x, ζ_k | k) = 0. The within-school part of x, whatever its size, cannot covary with an offset that does not vary within the school.
- **Between schools**, E[x | k] = μ_C1 + σ_C1√ICC_x b_k and E[ζ_k | k] = ζ_k. Their covariance is σ_C1√ICC_x · τρ_xζ.
- Written as SD × SD × correlation: Cov = (σ_C1√ICC_x) × τ × ρ_xζ. These are the SD of the school part of x, the SD of the offset, and their school-level correlation.

**Step 5. From covariance to slope.**
- The student-level correlation is Corr(x, ζ_k) = Cov/(σ_C1 τ) = ρ_xζ √ICC_x. It is diluted by √ICC_x: .5 × .447 = .224 at the design values.
- The slope of ζ_k on x among all C1 students is Cov/Var(x) = σ_C1√ICC_x τρ_xζ / σ²_C1 = τρ_xζ√ICC_x / σ_C1.
- With the minus sign from Δ_c (ζ_k enters the pair difference as −ζ_k), this is Equation 10.
- σ_C1 is left in the denominator because the covariance carries σ_C1 once and the variance carries it twice.

**Step 6. Why one sample gives about (K − 1)/K of it.** In a sample of K schools with m students each, ζ_k is constant within a school, so the sample covariance is a between-school sum:
- Σ_ik (x_ik − x̄)(ζ_k − ζ̄) = m Σ_k (x̄_k − x̄)(ζ_k − ζ̄).
- Its expectation is m(K − 1)·σ_C1√ICC_x τρ_xζ, because x̄_k's within-school noise is independent of ζ_k.
- Dividing by N − 1 = Km − 1 gives about (K − 1)/K of the population covariance.
- With K = 5 or 10 this is .8 or .9, which explains the "one sample" column in Section 3.

**Check** (cov_x_zeta_check.R; τ² = .25, ρ_xζ = .5, ICC_x = .2):

| σ²_T | Var(x): sim / formula | Cov(x, ζ_k): sim / formula | from the school part / the within part | Corr: sim / ρ√ICC | Slope: sim / τρ√ICC/σ_C1 |
|---|---|---|---|---|---|
| .5 | 1.499 / 1.5 | .1380 / .1369 | .1374 / .0006 | .225 / .224 | .0921 / .0913 |
| 1 | 1.001 / 1 | .1117 / .1118 | .1117 / .0000 | .223 / .224 | .1116 / .1118 |
| 1.5 | .500 / .5 | .0790 / .0791 | .0791 / −.0001 | .223 / .224 | .1580 / .1581 |

The covariance comes entirely from the school part. The within-school part gives 0 to Monte Carlo error. The variance of the school means of x is .28, not .20. It is ICC_x + (1 − ICC_x)/n with n = 10, because a sample mean of 10 students still carries within-school noise.

## 6. Reading the saved results

In the simulation itself, the slope error is read from the saved estimate: γ = mean(d1_hat_sr08x − d1) (sr08_cluster.R, line 180: `d1_5 <- bx[[2]]`, the coefficient of D × (x − x̄_T)).
