# The two terms added to Rubin's rules: math, formulas and code

*Justifies* the two terms added to Rubin's rules and where the offsets enter them (report Equation 8 and Appendix A), read from R/sr08_cluster.R (lines 65–117) and R/mechanism.R (lines 168–228). Sections 1–4 and 5.1 restate the report and the code; Sections 5.2–5.4 are derived here; Section 7 lists what is tested, and Section 9 tests Section 5.2 (results in counted_variance_check.md).

Rubin's total variance is written T_Rubin and the between-draw variance B_Rubin, so that neither is read as T (the treated group) or B (the T − C1 gap in mean x). The code calls them Tvar and var(Q).

The offset part of the estimate q is written Δq, as in phi_roh_deff_model.md.

**Notation** (the report's)
- i is a treated student (N_T of them). c(i) is its C1 match (leg 1, n_{C1:C2} students). t(i) is the exact C2 twin of a treated student with no C1 match (leg 2, n_{T:C2} students). φ = n_{T:C2}/N_T.
- The d sample is the n_{C1:C2} matched C1 students c, each with an exact C2 twin: n_{C1:C2} pairs, 2n_{C1:C2} rows. So every matched C1 student is used twice, in leg 1 and in the d sample.
- k is a treated (= local) school: K schools, n treated students each. j is a non-local school: J schools (J = ∞ means every C2 student has its own school).
- α_k and β_k are school k's shares of the n_{T:C2} T:C2 units and of the n_{C1:C2} C1:C2 pairs. α_j and β_j are C2 school j's shares of the twins in those two groups. Each set of shares sums to 1.
- ζ_k and ζ_j are school offsets with variance τ²; e is student noise with variance σ²_e. m = 50 draws of d̂ (the code calls it J).

**The case covered** is that of the Aim 2 mechanism runs: linear outcome (a = 0), δ₀ = δ₁ = 0, exact twins, within-school matching, and offsets independent of x (ρ_xζ = 0, ρ_φζ = 0). The outcomes (sr08_cluster.R, lines 74–98) are:
- treated i in school k: Y_i = f(x_i) + ζ_k + e_i;
- its C1 match c, in the same school k: Y_c = f(x_c) + ζ_k + e_c;
- the C2 twin of c, in school j: Y′_c = f(x_c) + d + ζ_j + e′_c;
- the C2 twin of a T:C2 unit i, in school j: Y_t(i) = f(x_i) + d + ζ_j + e″_i.

The C1 rows of the d sample use the same e_c as leg 1 (sr08_cluster.R, lines 79 and 96). That is the C1 reuse.

## 1. Rubin's rules as the code computes them

**The d model.** Y = β₀ + β₁x + dD + ε, by OLS over the 2n_{C1:C2} rows of the d sample.
- d̂ is the mean over the n_{C1:C2} pairs of (Y′_c − Y_c). The twins put the same x in both halves, so x carries no information on D.
- s² = RSS/(2n_{C1:C2} − 3) is the residual variance per row.
- The (X′X)⁻¹ entry for D is 1/Σ(D − ½)² = 2/n_{C1:C2}, so the model variance of d̂ is 2s²/n_{C1:C2}.

**The draws,** m = 1, …, 50:
- σ²_m = (2n_{C1:C2} − 3)s²/χ²_{2n_{C1:C2}−3}, and d_m ~ N(d̂, 2σ²_m/n_{C1:C2});
- Q_m = (1/N_T)[Σ_leg1 (Y_i − Y_c(i)) + Σ_leg2 (Y_i − Y_t(i) + d_m)];
- U_m = s²_r/N_T, where s²_r is the sample variance of the N_T differences r_i (leg 1: Y_i − Y_c(i); leg 2: Y_i − Y_t(i) + d_m).

**Combined** (Rubin, 1996, p. 477): q = Q̄, T_Rubin = Ū + (1 + 1/m)B_Rubin, where B_Rubin is the sample variance of the Q_m, and SE = √T_Rubin. The subscripts keep these apart from T, the treated group, and from B, the T − C1 gap in mean x (report, Section 2.2).

Q_m changes from draw to draw only through φd_m. So E(B_Rubin | data) = φ²Var(d_m | data) = φ²(2s²/n_{C1:C2})(2n_{C1:C2} − 3)/(2n_{C1:C2} − 5) ≈ 2φ²s²/n_{C1:C2}.

## 2. The estimate, piece by piece

Put the outcomes into q, with d̂ = d + (1/n_{C1:C2})Σ_c[(ζ_j(c) − ζ_k(c)) + e′_c − e_c]. Then d cancels, leg 1 leaves only the matching discrepancy f(x_i) − f(x_c(i)), and the random pieces enter q as follows:

| Random piece | How many | Coefficient in q |
|---|---|---|
| e_i, treated | N_T | +1/N_T |
| e″_i, C2 twin of a T:C2 unit | n_{T:C2} | −1/N_T |
| e′_c, C2 twin in the d sample | n_{C1:C2} | +φ/n_{C1:C2} (through d̂) |
| e_c, matched C1 student | n_{C1:C2} | −1/N_T (leg 1) − φ/n_{C1:C2} (through d̂) |
| ζ_k, treated school | K | φ(α_k − β_k) |
| ζ_j, non-local school | J | −φ(α_j − β_j) |

- ζ_k: it cancels in leg 1, because i and c(i) share school k. In leg 2 each T:C2 unit carries +ζ_k, which sums to +φα_k. Through d̂ each C1 row carries −ζ_k, which sums to −φβ_k.
- ζ_j: −φα_j from leg 2 and +φβ_j through d̂.
- The ζ rows are Equation 2, and the e_c row is the basis of Equation 8.

## 3. True variance against what T_Rubin counts

The matches depend on x only, so given the matches the pieces are independent. Var(q) is then the sum over the rows of count × coefficient² × variance. T_Rubin counts each unit as independent:

| Piece | True variance in q | Counted in Ū | Counted in (1 + 1/m)B_Rubin | Not counted |
|---|---|---|---|---|
| e_i | σ²_e/N_T | σ²_e/N_T | — | 0 |
| e″_i | n_{T:C2}σ²_e/N_T² | n_{T:C2}σ²_e/N_T² | — | 0 |
| e′_c | φ²σ²_e/n_{C1:C2} | — | φ²σ²_e/n_{C1:C2} | 0 |
| e_c | n_{C1:C2}σ²_e(1/N_T + φ/n_{C1:C2})² | n_{C1:C2}σ²_e/N_T² | φ²σ²_e/n_{C1:C2} | **2n_{T:C2}σ²_e/N_T²** (term 2, Section 4) |
| ζ_k, ζ_j | V_true (Equation 4) | φ²τ²[(1 − Σ_kα_k²) + (1 − Σ_jα_j²)]/n_{T:C2} | φ²τ²[(1 − Σ_kβ_k²) + (1 − Σ_jβ_j²)]/n_{C1:C2} | **V_true − counted** (term 1, Section 5) |

The counted columns are to leading order: they drop the factors 1 + 1/m = 1.02 and (2n_{C1:C2} − 3)/(2n_{C1:C2} − 5), and relative terms of order 1/n. The factor 1 + 1/m covers the draw noise in d̄ = mean of the d_m.

## 4. Term 2: the C1-reuse covariance (Equation 8)

The e_c row: (1/N_T + φ/n_{C1:C2})² = 1/N_T² + φ²/n_{C1:C2}² + 2φ/(N_T n_{C1:C2}). Times n_{C1:C2}σ²_e, the true variance is

  n_{C1:C2}σ²_e/N_T² + φ²σ²_e/n_{C1:C2} + 2φσ²_e/N_T.

Ū counts the first part and B_Rubin the second. The cross product is counted by neither, because Ū and B_Rubin treat leg 1 and the d sample as independent samples. With φ = n_{T:C2}/N_T it is

  2φσ²_e/N_T = 2n_{T:C2}σ²_e/N_T²,  so  SE_c = √(T_Rubin + 2n_{T:C2}σ²_e/N_T²)  (Equation 8).

- **Only student noise is shared.** ζ_k is also in Y_c, but it cancels in leg 1 under within-school matching. So it adds no covariance of this kind; its effect is in the ζ_k row (term 1).
- **It is the same in every draw,** because it uses no d_m. So adding it to each U_m or to T_Rubin gives the same total.
- **Which s² the code uses.** R/mechanism.R uses the d model's s² (lines 190–192). With offsets that s² is not σ²_e. From Section 5.2 (the B_Rubin part), *derived here; tested in Section 9, where observed/predicted is .980–.996 by cell*:

  E(s²) ≈ σ²_e + τ²[(1 − Σ_kβ_k²) + (1 − Σ_jβ_j²)]/2 = σ²_e + κτ².

  With near-equal shares, κ ≈ [(1 − 1/K) + (1 − 1/J)]/2. That is .82–.88 at J = 5 and .92–.98 at J = ∞ for K = 6–30. The observed excess, .90τ² (report, Section 3.2), lies between them. Setting by setting, Section 9 finds observed/predicted .980–.996 by cell. This is why the saved SE_c over-covers at τ² > 0, and why s² = σ²_e restores .95 (tested; Section 7).

## 5. Term 1: the school offsets (Equations 4–6)

### 5.1 True variance

From the ζ rows of Section 2, Δq = φΣ_k(α_k − β_k)ζ_k − φΣ_j(α_j − β_j)ζ_j. The offsets are independent of each other and of the matches, so

  V_true = φ²τ²[Σ_k(α_k − β_k)² + Σ_j(α_j − β_j)²]  (Equation 4).

### 5.2 What T_Rubin counts (derived here; tested in Section 9)

**Ū part.** A leg-2 difference carries ζ_k(i) − ζ_j(i), and a leg-1 difference carries no offset. For the values w_i = ζ_k(i) over the n_{T:C2} leg-2 units, with shares α_k, E(w̄²) = τ²Σ_kα_k². So

  E Σ_i (w_i − w̄)² = n_{T:C2}τ² − n_{T:C2}τ²Σ_kα_k² = n_{T:C2}τ²(1 − Σ_kα_k²).

The same holds for ζ_j with the shares α_j, and the two are independent. The leg-2 mean also carries d_m − d. Its offset part is the d sample's, so the leg-2 mean offset is Δq/φ. The between-leg term of the pooled variance is then of order V_true, which is small next to τ². Ū divides the pooled sample variance by N_T, so

  Ū offsets ≈ (n_{T:C2}/N_T²)τ²[(1 − Σ_kα_k²) + (1 − Σ_jα_j²)] = φ²τ²[(1 − Σ_kα_k²) + (1 − Σ_jα_j²)]/n_{T:C2}.

**B_Rubin part.** In the d model, the intercept and D centre the offsets of the C1 rows and of the C2 rows, each on their own mean. The same algebra over the n_{C1:C2} C1 rows (shares β_k) and the n_{C1:C2} C2 rows (shares β_j) gives E(RSS offsets) ≈ n_{C1:C2}τ²[(1 − Σ_kβ_k²) + (1 − Σ_jβ_j²)]. The slope on x takes up a negligible part, because x is independent of the offsets here. So s² carries τ²[(1 − Σβ_k²) + (1 − Σβ_j²)]/2, and with B_Rubin ≈ 2φ²s²/n_{C1:C2},

  B_Rubin offsets ≈ φ²τ²[(1 − Σ_kβ_k²) + (1 − Σ_jβ_j²)]/n_{C1:C2}.

**Sum:**

  V_counted(T_Rubin) ≈ φ²τ²{[(1 − Σ_kα_k²) + (1 − Σ_jα_j²)]/n_{T:C2} + [(1 − Σ_kβ_k²) + (1 − Σ_jβ_j²)]/n_{C1:C2}}.  (C1)

The benchmark V_counted = 2φ²τ²(1/n_{T:C2} + 1/n_{C1:C2}) is (C1) with every Σshare² set to 0, which is the case of many schools each holding few units. With J = 5, Σ_jα_j² ≈ Σ_jβ_j² ≈ 1/5, which is not small.

### 5.3 Part by part

Write each part as a multiple of base = 1/n_{T:C2} + 1/n_{C1:C2}:

| Part | True / base | Counted / base | Expected value |
|---|---|---|---|
| treated school (k) | deff_T = Σ_k(α_k − β_k)²/base | κ_T = [(1 − Σα_k²)/n_{T:C2} + (1 − Σβ_k²)/n_{C1:C2}]/base | κ_T ≈ 1 − 1/K for near-equal shares; deff_T by Equation 6 |
| non-local school (j) | deff_C2 = Σ_j(α_j − β_j)²/base | κ_C2 = [(1 − Σα_j²)/n_{T:C2} + (1 − Σβ_j²)/n_{C1:C2}]/base | both 1 − 1/J |

**The non-local part.** Each twin's school is uniform over the J schools (sr08_cluster.R, line 93), so the counts per school are multinomial:
- E Σ_j(α_j − β_j)² = Σ_j[Var α_j + Var β_j] = (1 − 1/J)(1/n_{T:C2} + 1/n_{C1:C2}). This is the report's E[deff_C2] = 1 − 1/J.
- E(1 − Σ_jα_j²) = (1 − 1/J)(1 − 1/n_{T:C2}), and the same with β_j and n_{C1:C2}. So E κ_C2 = 1 − 1/J to order 1/n.

So on average T_Rubin counts the non-local part correctly. Its true/counted ratio is 1, not 1 − 1/J. Only the treated-school part has a design effect against what T_Rubin counts, about deff_T/(1 − 1/K).

The ratio of true to counted offset variance is then

  V_true / V_counted(T_Rubin) = (deff_T + deff_C2)/(κ_T + κ_C2).  (C2)

Equation 5's deff_u = (deff_T + deff_C2)/2 equals (C2) only when κ_T = κ_C2 = 1.

**Example**, from Table 3 (N_T = 200, n = 10, so K = 20; J = 5): deff_T = .816 and deff_C2 = .797, so deff_u = .806. (C2) gives (.816 + .797)/(.95 + .80) = .92.

### 5.4 What follows from (C1)

- Equation 5 and Table 3's deff_u stay correct as defined, as true variance over the formula 2φ²τ²·base. But that formula is what T_Rubin counts only with many schools.
- "E[deff_C2] = 1 − 1/J" is right. But T_Rubin counts the same 1 − 1/J, so on average the non-local schools add no uncounted variance.
- The coverage results do not change. The a priori prediction (Figure 4A) uses V_true and each replication's own SE, not V_counted.

## 6. Where the terms enter Rubin's rules (Appendix A)

From Sections 1 and 5.2:
- the offsets of the T:C2 units enter Ū, through the sample variance of the N_T matched differences (sr08_cluster.R, line 115);
- the offsets of the d sample enter B_Rubin, through s² and the draws of d̂ (lines 107–112);
- both parts count each unit's offset as independent. Neither sees the school weights, so no single part is "rescaled" by deff_u;
- the C1-reuse covariance is in neither part; it is added as a constant.

*In words:* "The offsets of the T:C2 units enter the within-draw variance through the sample variance of the matched differences. Those of the d sample enter the between-draw variance through the residual variance of the d model. Both count each unit's offset as independent. The C1-reuse term is the same in every draw, so adding it to each within-draw variance gives the same total variance as adding it after the draws are combined."

## 7. What is tested and what is not

**Tested** (saved files, exact MCSEs):
- Term 2:
  - at τ² = 0, SE/EmpSE goes from 0.887 to 1.003 and coverage from .915 to .949;
  - with inexact twins, SE/EmpSE is 1.003 and 1.004, and coverage is .950;
  - at τ² > 0 with s² = σ²_e, coverage is .950–.951 and SE/EmpSE is 1.007–1.013.
- Term 1, the true side:
  - observed offset variance / V_true is 0.92–1.09 over 264 designs, and .966 of them are within 2 MCSE of 1;
  - deff_C2 is .797, against .800;
  - Equation 6 holds exactly, and the rise of roh_φ with n is real;
  - coverage predicted from V_true holds in .955 of 600 settings.

**Tested later** (Section 9; counted_variance_check.md):
- (C1), within about 2% in 600 paired settings; (C2) at Table 3's example, .85–.86 against .84 as ratios of means.
- E(s²) ≈ σ²_e + κτ², setting by setting (Section 4): observed/predicted .980–.996 by cell.

**The check,** from saved files in seconds: for each setting, take mean se_sr08² at τ² minus mean se_sr08² at 0 (same draws). Compare it with mean V_counted (saved) and with κ·V_counted. If it lands near κ·V_counted, (C1) holds. (Superseded by Section 9. The treated-school shares follow exactly from saved columns, and the non-local shares have exact expected values, so no rerun is needed.)

## 8. Code (quoted; only comments shortened)

**Rubin's rules,** R/sr08_cluster.R, lines 105–117. Code J is the report's m. The d sample is built at line 90, x12 <- c(xc[kc], xc[kc]): the matched C1 students kc and their twins.

```r
fit <- lm(y12 ~ x12 + D12)
k <- length(coef(fit)); n12 <- length(y12)
s2hat <- sum(resid(fit)^2) / (n12 - k)
dhat <- coef(fit)[["D12"]]; vD <- summary(fit)$cov.unscaled["D12", "D12"]
Q <- U <- dd <- numeric(J)
for (j in seq_len(J)) {
  sig2 <- if (length(kc) > 0 && n12 > k) (n12 - k) * s2hat / rchisq(1, n12 - k) else 0
  d <- rnorm(1, dhat, sqrt(vD * sig2)); dd[j] <- d
  y0 <- c(yc1[kc], y2t - d)
  Q[j] <- mean(yt_ord) - mean(y0)
  U[j] <- var(yt_ord - y0) / length(yt_ord)
}
qbar <- mean(Q); Tvar <- mean(U) + (1 + 1 / J) * var(Q)
```

**The two terms,** R/mechanism.R, lines 190–192, 200–201 and 224. Code names: nu = n_{T:C2}, nk = n_{C1:C2}, pi = φ, Nt = N_T, a_k/b_k = α_k/β_k, c_j/e_j = α_j/β_j.

```r
s2hat_d <- sum(lm.fit(cbind(1, c(xc[kc], xc[kc]), rep(0:1, each = nk)), c(y1w, y2w))$residuals^2) /
  (2 * nk - 3)
se_c <- sqrt(r1[["se_sr08"]]^2 + 2 * nu * s2hat_d / Nt^2)                       # Equation 8
base <- 1 / nu + 1 / nk
S_T <- sum((a_k - b_k)^2); S_C2 <- sum((c_j - e_j)^2)
V_true = pi^2 * s$tau2 * (S_T + S_C2), V_counted = pi^2 * 2 * s$tau2 * base   # Equations 4 and 5
```

## 9. The counted-variance check: math (run; results in counted_variance_check.md)

**Result.** Run on the 600 paired settings. (C1) holds within about 2% (within 2 MCSE in .887 of settings at J = 5 and .927 at J = unlimited); the report's formula is rejected at J = 5 in all 300 settings (T_Rubin counts .84–.92 of it). One term was added to the prediction: the wider d draws at τ² > 0 also enlarge the between-leg term of Ū (PU2 in counted_variance_check.R, about 1% of P_B). The s² sub-check passes within 2% (observed/predicted .980–.996).

**Idea.** In each cell, the τ² = 0 setting and the τ² > 0 settings share every draw: x, the matches, the student noise, and the random numbers of the d̂ draws (R/mechanism.R, pairs at lines 350–358; the offsets come from pre-drawn numbers and use no stream). Only the offsets differ. So in replication r,

  Δ_r = T_Rubin,r(τ²) − T_Rubin,r(0) = se_sr08,r²(τ²) − se_sr08,r²(0)

is what T_Rubin counts for the offsets in that replication, plus cross terms of offsets and noise whose mean is 0.

**Three candidates for E(Δ_r)**, all per replication:
- the benchmark: V_counted,r = 2φ²τ²(1/n_{T:C2} + 1/n_{C1:C2}) (saved);
- (C1), written out below with saved columns only;
- V_true,r (saved). If T_Rubin counted the offsets correctly, Δ would match V_true.

**The treated-school shares, from saved columns.** With equal school sizes (n per school, K = N_T/n) and within-school matching, α_k = φ_k/(Kφ) and β_k = (1 − φ_k)/(K(1 − φ)). With V_φ = mean_k(φ_k − φ)² (saved as var_pi_k):

  Σ_kα_k² = [1 + V_φ/φ²]/K,  Σ_kβ_k² = [1 + V_φ/(1 − φ)²]/K.

(From Σ_kφ_k² = K(φ² + V_φ) and Σ_k(1 − φ_k)² = K((1 − φ)² + V_φ).)

**The non-local shares** are not saved. Given n_{C1:C2} and n_{T:C2}, their expected values are exact, because each twin's school is uniform over the J schools:

  E Σ_jα_j² = 1/J + (1 − 1/J)/n_{T:C2},  E Σ_jβ_j² = 1/J + (1 − 1/J)/n_{C1:C2}  (J = ∞: 1/n_{T:C2} and 1/n_{C1:C2}).

(C1) is linear in these sums, so using their expected values leaves the expected prediction unchanged.

**(C1) in full,** from Sections 1 and 5.2:
- Ū part. The within-leg-2 term, plus the between-leg term (S_T and S_C2 saved):

  P_U = τ² { n_{T:C2}[(1 − Σ_kα_k²) + (1 − Σ_jα_j²)] + (n_{C1:C2}n_{T:C2}/N_T)(S_T + S_C2) } / [N_T(N_T − 1)].

- B_Rubin part. With E(1/χ²_ν) = 1/(ν − 2) and the predicted change in s²,

  Δs²_pred = τ² n_{C1:C2}[(1 − Σ_kβ_k²) + (1 − Σ_jβ_j²)]/(2n_{C1:C2} − 3),

  P_B = (1 + 1/m) φ² (2/n_{C1:C2}) [(2n_{C1:C2} − 3)/(2n_{C1:C2} − 5)] Δs²_pred = (1 + 1/m) φ² τ² · 2[(1 − Σ_kβ_k²) + (1 − Σ_jβ_j²)]/(2n_{C1:C2} − 5).

- Prediction: P_r = P_U + P_B. To leading order this is (C1). It leaves out the part of the offsets taken up by the slope on x (relative size about 1/n_{C1:C2}) and the cross terms with mean 0.

**A sub-check on s² alone (the B_Rubin part).** s² is saved in both runs (s2hat_d, tau1_c2share and school_size runs; not saved in the offsets run). Δs²_r = s²_r(τ²) − s²_r(0) should average Δs²_pred.

**Statistics, per setting** (R = 2,000 replications):
- R_obs = mean_r Δ_r / mean_r V_counted,r and R_C1 = mean_r P_r / mean_r V_counted,r. The benchmark predicts 1.
- z = mean_r(Δ_r − P_r)/MCSE, with MCSE = sd_r(Δ_r − P_r)/√R. The same for Δs²_r − Δs²_pred.
- Actual true-to-counted ratio: mean_r V_true,r / mean_r Δ_r, set against deff_u = mean(D + D2)/2 and against (C2).
- Cells: J (5, ∞) × τ² × n. Settings that share draws are counted once in a cell's MCSE, as in report/R/exact_mcse.R.

**Pass criteria.**
- (C1) passes in a cell if |z| ≤ 2, or if P misses by less than 2%, the size of the terms left out.
- The benchmark fails at J = 5 if R_obs is more than 2 MCSE below 1.
- The two predictions are far apart at J = 5: (C1) gives R ≈ [(1 − 1/K) + (1 − 1/J)]/2 = .82–.88 for K = 6–30, and the benchmark gives 1. At J = ∞ they are close (.92–.98 against 1), so J = ∞ is the control.

**What it would settle.**
- R_obs near R_C1: (C1) holds. The benchmark needs the share factors to give what T_Rubin counts, and (C2), not deff_u, is the true-to-counted ratio.
- R_obs near 1: Section 5.2 is wrong, and the benchmark is what T_Rubin counts.

**Data and cost.**
- Saved files only: results/mechanism/offsets, tau1_c2share and school_size, reps/setting_*.rds and meta.rds.
- Columns: se_sr08, s2hat_d, V_counted, V_true, S_T, S_C2, D, D2, var_pi_k, pi_c2 (φ), n_pairs (n_{C1:C2}), n_c2 (n_{T:C2}). From meta: N_T, n, M (J), τ², ρ, r_pi (ρ_φζ).
- Settings: ρ_xζ = 0 and ρ_φζ = 0 (all within-school matching, exact twins, a = δ₁ = 0). That is the offsets run (N_T = 200; n = 10, 20; τ² = .1, .25), the tau1_c2share run (τ² = 1) and the school_size run (N_T = 180; n = 6, 10, 18, 30; τ² = .25, 1), each with J = 5 and ∞.
- Seconds to run; no new simulation; the RUNNING.txt lock while it runs.