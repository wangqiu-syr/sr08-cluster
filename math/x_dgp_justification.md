# Why x_ik = μ_g + σ_g√ICC_x b_k + σ_g√(1 − ICC_x) z_ik: math and sources

*Justifies* the covariate model of report Section 2.2. The code is R/sr08_cluster.R, lines 70–74:
```r
if (s$icc_x > 0) {
  zt <- sqrt(1 - s$icc_x) * zt + sqrt(s$icc_x) * zb[skt]      # treated, school skt
  zc <- sqrt(1 - s$icc_x) * zc + sqrt(s$icc_x) * zb[skc]      # C1, school skc (same zb for the same k)
}
xt <- s$B / 2 + sqrt(s$s2t) * zt; xc <- -s$B / 2 + sqrt(2 - s$s2t) * zc
```
The citations are standard texts, given at chapter level. Page numbers were not checked here.

## 1. It is the random-intercept (one-way random-effects) model, written with ICC_x

**The model.** For student i in school k:

  x_ik = μ + u_k + ε_ik,  u_k ~ N(0, σ²_u),  ε_ik ~ N(0, σ²_ε),  all independent.  (1)

This is the one-way analysis of variance with random effects, the null model of multilevel analysis.
- Raudenbush & Bryk (2002), Chapter 2: the one-way ANOVA with random effects.
- Snijders & Bosker (2012), Chapter 3, the intraclass correlation.
- For school designs in education: Hedges (2007).

**ICC as a ratio.** The intraclass correlation is defined as

  ICC = σ²_u / (σ²_u + σ²_ε),  (2)

the share of the variance of x that lies between schools (Fisher, 1925, Chapter 7; Raudenbush & Bryk, 2002; Snijders & Bosker, 2012).

**ICC as a correlation.** For two students i ≠ i′ in the same school:
- Cov(x_ik, x_i′k) = Cov(u_k + ε_ik, u_k + ε_i′k) = Var(u_k) = σ²_u.
- Var(x_ik) = σ²_u + σ²_ε.
- So Corr(x_ik, x_i′k) = σ²_u/(σ²_u + σ²_ε) = ICC.

**Re-parametrize by the total variance σ² and the ICC.** From (2), σ²_u = ICC·σ² and σ²_ε = (1 − ICC)·σ². Write each normal variable as its SD times a standard normal:

  u_k = σ√ICC · b_k,  ε_ik = σ√(1 − ICC) · z_ik,  b_k, z_ik ~ N(0, 1), independent.

Putting these into (1) gives the form in the code:

  **x_ik = μ + σ√ICC b_k + σ√(1 − ICC) z_ik.**  (3)

**Check of (3).**
- Var(x) = σ²·ICC·1 + σ²(1 − ICC)·1 = σ².
- The between-school variance is Var(σ√ICC b_k) = ICC·σ².
- Its share is ICC·σ²/σ² = ICC, as (2) requires.

## 2. Properties the study uses

1. **Marginal distribution.** x_ik is a sum of independent normals, so x_ik ~ N(μ, σ²) for every ICC.
   - Each group keeps SR08's distribution: x_T ~ N(B/2, σ²_T) and x_C1 ~ N(−B/2, 2 − σ²_T).
   - At ICC_x = 0 the code skips the mixing (`if (s$icc_x > 0)`), so the draws are SR08's independent draws. SR08's design is the ICC_x = 0 case of this one.
2. **School means.** The mean of n students in school k is x̄_k = μ + σ√ICC b_k + σ√(1 − ICC) z̄_k. So
   - Var(x̄_k) = σ²[ICC + (1 − ICC)/n];
   - relative to σ²/n, this is 1 + (n − 1)·ICC, Kish's (1965) design effect, with roh = ICC.
   - The check run found .28 = .2 + .8/10 at n = 10 (cov_x_zeta_check.R, gamma_eq10.md, Section 5).
3. **The school part.** σ√ICC b_k is the population school mean minus μ, with SD σ√ICC. It is the b_k part that the offsets ζ_k are tied to through ρ_xζ, which gives Cov(x, ζ_k) = σ√ICC·τρ_xζ (gamma_eq10.md, Section 5).

## 3. What is a design choice, not a standard result: one b_k for both groups

Within each group, (3) is the standard model. Across groups, the code makes two choices:
- **The same b_k for the treated and the C1 students of school k** (`zb[skt]` and `zb[skc]` with the same k).
- **Each group's school part is scaled by its own σ_g.** It is σ_T√ICC b_k for T and σ_C1√ICC b_k for C1.

What follows from these choices:
- **The same ICC_x in both groups.** Each group's between-school share is ICC_x, which follows from (2) within each group.
- **Perfectly correlated school parts.** Corr(σ_T√ICC b_k, σ_C1√ICC b_k) = 1. A school that is high on x is high for both groups, by the same number of each group's SDs.
- **The T − C1 gap varies with b_k whenever σ_T ≠ σ_C1.**
  - Gap_k = B + √ICC_x(σ_T − σ_C1) b_k (report, Appendix B, "Sign rule").
  - This is what makes φ_k move with b_k, and so what gives the offset term (Equation 9) the sign of σ²_T − 1.
  - Under a different choice the gap would not move with b_k, and Equation 9 would be about 0 through this route. One such choice is a shared school shift of equal size in raw units, s·b_k for both groups (which gives different ICCs by group).
  - So **the sign rule of Equation 9 rests on this scaling choice.** It is not a consequence of (1)–(2) alone.

Ways to justify the choice in the paper:
1. It keeps SR08's two marginal distributions exactly (property 1), with one ICC_x for the covariate.
2. It models one school-level factor that shifts both groups by the same number of their own SDs. One example is a school's intake level on a test scaled within each group.
3. It nests SR08: at ICC_x = 0 the covariate is SR08's. At σ²_T = 1 (σ_T = σ_C1) the two scalings agree, and the gap does not move with b_k.

The report states this choice in its Limitations ("School part of x").

## 4. References (to check against the sources, with pages)

- Fisher, R. A. (1925). *Statistical methods for research workers*. Oliver and Boyd. (Chapter 7, intraclass correlations and the analysis of variance.)
- Hedges, L. V. (2007). Effect sizes in cluster-randomized designs. *Journal of Educational and Behavioral Statistics, 32*(4), 341–370.
- Kish, L. (1965). *Survey sampling*. Wiley. (Design effect 1 + (n − 1)roh; cited in the report.)
- Raudenbush, S. W., & Bryk, A. S. (2002). *Hierarchical linear models: Applications and data analysis methods* (2nd ed.). Sage. (Chapter 2, the one-way ANOVA with random effects and ρ = τ₀₀/(τ₀₀ + σ²).)
- Snijders, T. A. B., & Bosker, R. J. (2012). *Multilevel analysis: An introduction to basic and advanced multilevel modeling* (2nd ed.). Sage. (Chapter 3, the intraclass correlation.)
