# Counted-variance check: results

*Justifies* the statement in Appendix A that Rubin's rules count .84–.92 of the benchmark V_counted with J = 5 and .94–1.03 with an unlimited pool, by testing (C1) of rubin_terms_model.md, Section 9. Code: counted_variance_check.R; coverage by τ²: report/R/coverage_direction.R. Results: results/counted_variance_settings.csv (600 settings) and results/counted_variance_cells.csv (28 cells).

**Question.** How much offset variance does T_Rubin count? The benchmark V_counted = 2φ²τ²·base, or the share-weighted (C1)?

**Data.** 600 paired settings: τ² > 0 against the τ² = 0 setting with the same draws, ρ_xζ = 0, ρ_φζ = 0, within-school matching, exact twins, 2,000 replications each (offsets run: τ² .1, .25, N_T = 200; tau1_c2share run: τ² 1; school_size run: τ² .25, 1, N_T = 180, n = 6–30). Per replication, Δ_r = se_sr08²(τ²) − se_sr08²(0). The treated-school shares Σα_k², Σβ_k² are computed exactly from the saved var_pi_k and φ. The non-local shares are not saved, so their exact expected values are used (multinomial; exact at J = ∞).

## Result 1: (C1) holds within about 2%; the benchmark fails at J = 5

R = mean Δ / mean V_counted (what T_Rubin counts, as a share of the benchmark V_counted). The benchmark predicts 1.

| J | Settings | R observed (cell range) | (C1) predicts (cell range) | Benchmark within 2 MCSE | (C1) within 2 MCSE |
|---|---|---|---|---|---|
| 5 | 300 | .879 (.835–.917) | .887 (.846–.936) | 0 of 300 (cell z −8 to −18) | .887 of settings (cell z −2.2 to 0) |
| unlimited | 300 | .989 (.943–1.028) | .990 (.949–1.041) | .53 of settings | .927 of settings |

- With J = 5, T_Rubin counts 8–17% less than the benchmark V_counted, as (C1) predicts.
- With an unlimited pool the benchmark also misses when the treated schools are few (n = 30, K = 6: R = .943–.945, z −7 to −8.5) or many and small (n = 6, K = 30: R = 1.028, z +3.5 to +5.2, mostly the (1 + 1/m) factor of Rubin's rules). (C1) follows both.
- (C1) is 1–2.4% high at J = 5. The s² sub-check below shows the same small excess. The likely reason, untested, is the part of the offsets taken up by the slope on x, which (C1) leaves out.

## Result 2: the d model's s² rises by κτ², within 2%

The tau1_c2share and school_size runs (s² saved): Δs² observed / predicted = .980–.996 by cell (mean .984 at J = 5, .992 unlimited); within 2 MCSE in .75 and .83 of settings. This tests setting by setting the claim s² ≈ σ²_e + κτ² (rubin_terms_model.md, Section 4).

## Result 3: true over counted, at Table 3's example

N_T = 200, n = 10, J = 5: T_Rubin counts .893, .898 and .901 of the benchmark V_counted at τ² = .1, .25 and 1. Measured as ratios of means over replications:
- V_true / V_counted (the benchmark) = .77;
- V_true / what T_Rubin counts = .85–.86; (C2) predicts .84.

The report's deff_u = .806 (Table 3) is the mean of per-replication ratios against the benchmark. On either measure, the true-to-counted ratio is about 1/.89 ≈ 1.12 times the benchmark ratio. Across all 600 settings V_true / counted is .85–.95 by cell: T_Rubin counts at least as much offset variance as the offsets add.

## Result 4: the offsets raise coverage here; the shortfall is there without them

Coverage of Rubin's rules with the constant d (|q| ≤ 1.96·SE; true effect 0), cell means over the same paired settings (coverage_by_tau2.R):

| | τ² = 0 | τ² = .1 | τ² = .25 | τ² = 1 |
|---|---|---|---|---|
| N_T = 200, n = 10, 20 | .915–.916 | .918–.923 | .920–.927 | .929–.938 |
| N_T = 180, n = 6–30 | .919–.921 | — | .924–.926 | .930–.935 |

Coverage rises with τ² in every one of the 16 groups (run × n × J). This fits Result 3: T_Rubin counts at least the offset variance, so the offsets narrow the shortfall rather than cause it. The shortfall at τ² = 0 is the C1-reuse covariance (the report's Section 3.2 and Figure 4C: .915 → .949 with the C1-reuse SE). In the main grid the constant d covers .933 at τ² = 0 and .935 at τ² = .25 (report, lines 313 and 317), so the offsets do not lower coverage there either.

## What it settles

- (C1) is what T_Rubin counts, within about 2%. The benchmark V_counted = 2φ²τ²·base is not what Rubin's rules count, unless the treated and non-local schools are many.
- Equation 5's deff_u stays correct as defined (true over the benchmark).
- The coverage results and the a priori prediction stand; they use each replication's own SE.
- The reading that the offsets add variance that Rubin's rules do not include, and so lower coverage, is not supported in these designs: coverage rises with τ² (coverage_direction_math.md).
