# Why coverage rises with τ²: the math and its test

*Justifies* the statement in Section 3.2 that school offsets raise coverage when Rubin's rules count their variance more fully than the rest of the variance (550 of 600 paired settings). Code: coverage_direction_check.R. Results: results/coverage_direction_settings.csv.

**The case.** Within-school matching, ρ_xζ = 0 and ρ_φζ = 0, true effect 0. Every τ² > 0 setting is paired with the τ² = 0 setting that shares all its draws.

## 1. Two pieces of variance, two counting rates

**The estimate.** q(τ²) = q(0) + Δq. Given the matches, the offset error Δq has mean 0 and variance V_true, and is independent of the rest of q. So

  Var q(τ²) = V₀ + V_true,  V₀ = Var q(0).

(Tested: the variance ratio of Table 3 is .99–1.03.)

**The standard error.** SE²(τ²) = SE²(0) + Δ, where E Δ = C is the offset variance that T_Rubin counts ((C1), tested within 2%; counted_variance_check.md).

**Two counting rates.**
- Without offsets: r₀² = E SE²(0)/V₀. It is below 1 because the C1-reuse covariance is left out (Equation 8). In these runs r₀² = .74–1.00, about .8 on average (SE/EmpSE ≈ .89).
- For the offsets: c/v = C/V_true, the share of the offset variance that is counted. Both C and V_true are proportional to τ², so c/v does not depend on τ². In these runs c/v = .54–1.36, about 1.05–1.10 on average. (It is 1 over the true-to-counted ratio of counted_variance_check.md.)

## 2. r² is a weighted average of the two rates

With w = V_true/(V₀ + V_true), the offsets' share of Var q,

  r²(τ²) = E SE²(τ²)/Var q(τ²) = [r₀²V₀ + (c/v)V_true]/(V₀ + V_true) = (1 − w)·r₀² + w·(c/v).

w rises from 0 toward 1 as τ² grows, and the two rates do not change with τ². So r² moves from r₀² toward c/v:

  r² rises with τ²  ⇔  c/v > r₀².

**Coverage.** Without bias, coverage = 2Φ(1.96·r) − 1 (Equation 7), which rises with r. So

  **coverage rises with τ² if and only if c/v > r₀²**, and as τ² grows it tends to 2Φ(1.96√(c/v)) − 1.

**In words.** The offsets raise coverage when Rubin's rules count them more fully than they count the rest of the variance. Being counted in full is not needed. Here the rest is counted at r₀² ≈ .79, so the offsets lower coverage only if less than about 79% of their variance is counted, that is, if true over counted exceeds about 1/.79 = 1.27.

**Example.** Take r₀² = .79, c/v = 1.10 and w = .33 (the average offset share at τ² = 1):
- τ² = 0: r = .889, coverage = 2Φ(1.742) − 1 = .918.
- τ² = 1: r² = .67 × .79 + .33 × 1.10 = .892, r = .945, coverage = 2Φ(1.851) − 1 = .936.

The observed ranges are .915–.921 at τ² = 0 and .929–.938 at τ² = 1.

**Same logic, other SEs.** With the C1-reuse SE, r₀² ≈ 1, so offsets with c/v > 1 push coverage above .95. That is the slight over-coverage, .955–.967, in Table 3. The clustered d's standard error includes a school variance, so it presumably counts still more of the offset variance (not computed here); it covers .974–.991 at τ² = 1 (Table 3).

## 3. Test, setting by setting (600 paired settings)

- **The formula for r².** Predicted against observed r²(τ²): correlation .973, mean absolute gap .013.
- **The condition.** c/v > r₀² holds in 550 of 600 settings.
- **Coverage change.** Coverage rises in 494 settings (by more than 2 MCSE in 237), falls in 97 and is equal in 9. The mean predicted change is +.009 and the mean observed change +.0093; predicted and observed changes correlate .82.
- **The 50 settings where the condition fails.** These are large schools (n = 18 or 30 in 45 of them) with many local controls (N_C1/N_T = 5 in 41), where deff_u reaches 1.5 and c/v falls to .54. Here r₀² is about .95, because few treated students need C2 and the C1-reuse covariance is small. The predicted fall is small (mean −.002); observed: none is beyond 2 MCSE (z −1.8 to +1.9), mean +.001.
- **Falls beyond 2 MCSE.** There are 6 of 600, all in settings where the condition holds. That is about what 600 tests at this level give by chance.

## 4. What this settles

- The shortfall is there without offsets: .915–.921 at τ² = 0, from the C1-reuse covariance.
- The offsets narrow it, because in these designs Rubin's rules count the offset variance more fully than the rest. On average they count slightly more than the offsets add: c/v ≈ 1.05–1.10.
- Offsets would lower coverage where c/v < r₀². In these runs that happens only with large schools and many local controls, and there the effect is too small to detect.

