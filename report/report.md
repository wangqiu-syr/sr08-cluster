# Local/Non-Local Matching with Clustered Data: Extending the Stuart–Rubin Design to Schools

[Qiu Wang](https://orcid.org/0000-0003-1635-8050) (Syracuse University) · Version 1.0.1 · December 2026 · Code and data: https://github.com/wangqiu-syr/sr08-cluster (v1.0.0: https://doi.org/10.5281/zenodo.25607156)

Text and figures: [CC BY 4.0](../LICENSE-report). Code: [MIT](../LICENSE). How to reproduce every number: the [README](../README.md).


## Abstract

This study extends a matching estimator with non-local controls to students clustered in schools. Stuart and Rubin (2008) match treated students to local controls first and to a non-local pool for the rest, adjusting the non-local outcomes by an estimated local/non-local difference d. The treatment effect on the treated (ATT) is the mean of the matched differences. Their estimator treats students as independent, although students in a school share outcome offsets, and the school part of a covariate can be related to them. Two families of simulations (4,320 and 1,728 settings) test formulas for the bias and the variance. First, offsets unrelated to the covariate add no bias. When the true d changes linearly with the covariate, a constant d is biased by an extrapolation term, which a covariate-varying d removes; a curved difference is not removed. Second, the offsets add variance through a design effect. The coverage of nominal 95% intervals with a constant d is below .95 even without offsets (.915–.921), because the standard error omits the covariance from reusing local controls. Rubin's rules count the offset variance more fully than the rest of the variance, so the offsets narrow this shortfall slightly (.919–.937), as the formulas predict. A clustered model for d (a random school intercept in the d regression) brings coverage to .94–.97 when the offset variance τ² is at most .25, and the standard error that includes this covariance restores .95 when its student variance excludes the school offsets. Third, when the offsets track the school part of the covariate, a separate bias arises. It is positive when the offset–covariate correlation and the difference between the treated and local-control covariate variances have the same sign, and negative when they differ. A school-mean (Mundlak) term removes the slope error of the covariate-varying d but not this bias. Under pooled matching (a C1 match from any school, not only the treated student's own), the local pairs also carry an offset gap of about −0.09 that no model for d removes, and within-school matching removes it.

*Keywords:* matching, clustered data, non-local controls, design effect, school confounding, simulation

## 1. Introduction

Matching estimators of a treatment effect compare treated units with control units that have similar covariates. When the controls come from the same place as the treated units, they share the local conditions that the covariates record. Evaluations in education often lack enough such controls. A school that adopts a program may have few untreated students, or untreated students who differ from the treated ones on prior achievement. Treated units without a close local match then need controls from somewhere else, and those controls differ from local ones in ways the covariates do not record.

Stuart and Rubin (2008) proposed an estimator for this setting. Treated units (T) are matched first to local controls (C1). Units without a close local match are matched to a non-local pool (C2). Because C2 units may differ systematically from C1 units at the same covariate value, the C2 outcomes are adjusted by an estimated difference d. That difference is estimated from C1 units matched to C2 units. The estimator therefore involves matching in three places, which I call legs: T with C1 (T:C1), T with C2 (T:C2), and C1 with C2 (C1:C2). Their own data were clustered: one treated school, one local comparison school, and a "pseudoschool" built from students of other schools (Stuart & Rubin, 2008, p. 286). Their outcome model lets d vary with the covariate (p. 293, Equations 2 and 3), but their adjustment estimates one constant d (pp. 299–300), and their bias reduction falls as that interaction grows (Table B2, p. 302). Their simulation draws independent units with an infinite pool of exact non-local twins (Eq. 4, p. 294). The variance of the treatment effect estimate follows the multiple-imputation rule (Appendix A, step 8, p. 300).

Methods for matching with clustered data address a different part of the problem. Within-cluster matching balances cluster-level confounders exactly but leaves treated units unmatched when clusters are small (Arpino & Mealli, 2011; Cannas & Arpino, 2019). Preferential within-cluster matching first matches within the cluster and then moves the remaining treated units to controls in other clusters (Cannas & Arpino, 2019). Neither approach adjusts the non-local matches for a group difference. In earlier work on hierarchically structured data I paired clusters first and matched units within each pair (Wang, 2010; 2015). Those simulations left out the non-local adjustment. In them the cluster-level residuals had the same distribution in treated and comparison clusters, so a cluster-varying group difference never arose.

The question this study answers is what clustering does to Stuart and Rubin's estimator. Students in one school share a school offset ζ on the outcome. The offsets enter the three legs (Figure 2A) with different weights. The d sample (the C1:C2 pairs from which d is estimated) comes from a few schools, so its pairs share offsets. When the school part of the covariate is related to ζ, the offsets are confounded with the covariate. Two corrections from the single-level study of the same estimator are used as tools in this study (Wang, 2026b). The first is a covariate-varying d (the score-varying d of Wang, 2026b), which allows the C1 and C2 response surfaces to differ in slope (Rubin, 1973a). The second is a term in the standard error for the reuse of C1 units in two legs.

The study answers research questions in three aims:
1. **Bias.** Do school offsets bias the estimator when d is constant, and when d changes with the covariate?
2. **Variance, standard error and coverage.** Do the offsets add variance by a design effect? Do the model standard error, the C1-reuse standard error and a clustered model for d keep coverage at .95?
3. **School confounding.** When the offsets track the school part of the covariate, what bias remains? Do the Mundlak term or within-school matching remove it?

Section 2 describes the simulation by the ADEMP structure (Figure 1; Morris et al., 2019; Siepe et al., 2024). For each aim it states the prediction formula that the simulation tests. Section 3 reports the results by aim. Section 4 discusses them and their limitations, and Section 5 states what is established.

## 2. Method

**Figure 1**

*Simulation Design by the ADEMP Structure*

![Figure 1](F0_simulation_flowchart.png)

*Note.* Counts of settings are those of Table 1. ζ = school offset on the outcome, b_k = standardized school part of the covariate x, ρ_xζ = their correlation, d = the C2 − C1 difference, deff = design effect, SE = standard error, MCSE = Monte Carlo SE, γ = slope error. The other symbols are defined in Sections 2.1–2.4.

### 2.1 Aims and hypotheses

**The estimator.** K schools hold the treated students and the local controls, with n treated students per school and N_T treated students in all. Each treated student i is matched to one C1 student c(i) on the covariate x. A treated student with no C1 student within the caliper gets an exact twin t(i), a C2 student with the same x. Each matched C1 student also gets an exact C2 twin, and the C1 students with their twins form the d sample, C1:C2. With D = 1 for C2 and 0 otherwise, d̂ is the coefficient of D in a regression of Y on x and D in the d sample. With φ the share of treated students matched in C2, the estimate of the average treatment effect on the treated (ATT) is

q = (1/N_T) [ Σ_{i ∈ T:C1} (Y_i − Y_c(i)) + Σ_{i ∈ T:C2} (Y_i − Y_t(i) + d̂) ].  (1)

In Stuart and Rubin's procedure d̂ is drawn m = 50 times from its estimated sampling distribution, and the results are combined by Rubin's (1996, p. 477) rules. The true effect is 0 in every setting, so q is its own error: its mean over replications is the estimated bias, and coverage is the share of intervals that contain 0. Figure 2 shows the design anatomy (panel A) and where school offsets enter it (panels B and C).

**Figure 2**

*Anatomy of the Clustered Local/Non-Local Design*

![Figure 2](figures/figure1_anatomy.png)

*Note.* Illustration with exemplary values, not data.
- A: Treated schools k hold treated students (T, circles) and local controls (C1, squares). C2 twins (triangles) come from J non-local schools. Each school has an offset, ζ_k or ζ_j, and b_k is the standardized school part of x. Leg 1 pairs a treated student with a C1 student. Leg 2 pairs a treated student without a local match with its C2 twin. Leg 3 pairs C1 students with their C2 twins, and d is estimated on C1:C2 pairs.
- B: Under within-school matching the offsets cancel in leg 1. They enter legs 2 and 3 with the weights α_k − β_k, which are proportional to φ_k − φ, the school's share matched in C2 minus the overall share, under within-school matching with equal school sizes (Equation 2). Their variance is the counted variance times deff_u (Equations 4–6).
- C: Under pooled matching, in which a C1 match may come from any school, the local pairs carry an offset gap (Equation 11). Under within-school matching the offsets enter only through the weights (Equation 9).
- D: The constant d̂ is biased by −φδ₁Δx in the extrapolation (Equation 3). Under school confounding, the covariate-varying d̂ has a slope error γ (Equation 10). The Mundlak school-mean term removes it. The black dashed line is the true d(x).

**Aim 1: bias with school offsets.** Let u = ζ_j − ζ_k be the C2–C1 offset difference in a matched comparison. Because d̂ from exact twins equals the mean pair difference, the offset part of q is

offset error = −φ (ū_{T:C2} − ū_{C1:C2}) = φ Σ_k (α_k − β_k) ζ_k − φ Σ_j (α_j − β_j) ζ_j,  (2)

where α_k and β_k are school k's shares of the T:C2 units and of the C1:C2 pairs, and α_j and β_j are the same shares for C2 school j. Equation 2 is an identity for the plug-in estimate (derivation in Appendix B). The minus sign arises because each T:C2 difference contains −u, whereas d̂ adds the mean u of the d sample. Under within-school matching ζ_k cancels in leg 1, because a treated student and its local match share it (Figure 2B). When the offsets are unrelated to the covariate, the weights are unrelated to the offsets, so the offset error has mean 0. This gives *Hypothesis 1a:* school offsets unrelated to x add no bias (Figure 3A).
When the true difference changes with x, d(x) = δ₀ + δ₁x, a constant d̂ estimates d at the mean of the d sample. It is applied to the treated units in T:C2, which lie Δx = x̄_{T:C2} − x̄_{C1:C2} away. The bias is

bias ≈ −φ δ₁ Δx,  (3)

the slope-difference term of Rubin (1973a, p. 168) applied to the C2 and C1 surfaces (Wang, 2026b, Eq. 6). A covariate-varying d, d̂(x) = d̂₀ + d̂₁(x − x̄_T), where x̄_T is the mean of x over all N_T treated students, removes it when d is linear in x (Rubin, 1973b, p. 187). When the gap is curved, d(x) = δ₀ + δ₁x + dq·x², the curvature adds a bias of −φ·dq·Δx², where Δx² is the mean over T:C2 of x² minus what the d model uses for x². The constant d̂ uses the mean of x² over C1:C2, so its bias is −φδ₁Δx − φ·dq·Δx². The covariate-varying d uses λ₀ + λx, the least-squares line of x² on x over the C1:C2 pairs, so Δx² is the mean over T:C2 of the residual x² − λ₀ − λx. Because the covariate-varying d removes −φδ₁Δx, its bias is −φ·dq·Δx². *Hypothesis 1b:* the bias follows Equation 3 and its curved version, and the covariate-varying d removes the linear part (Figures 3B and 3C).

**Aim 2: variance, standard error and coverage.** Given the matches, the offset error in Equation 2 has variance

V_true = φ²τ² [ Σ_k (α_k − β_k)² + Σ_j (α_j − β_j)² ],  (4)

with τ² = Var(ζ), so τ is the SD of the offsets. Rubin's rules see the offsets only as student-level spread. The benchmark V_counted = 2φ²τ²(1/n_{T:C2} + 1/n_{C1:C2}), where n_{T:C2} = φN_T is the number of treated students matched in C2 and n_{C1:C2} is the number of C1:C2 pairs, is the offset variance if each student in the T:C2 and C1:C2 comparisons had an offset of their own. Rubin's rules count about this much when the treated and non-local schools are many, and less when they are few (Appendix A). The ratio V_true / V_counted is a design effect in the sense of Kish (1965, p. 162). With u = ζ_j − ζ_k the offset difference of a pair, deff_u is the design effect of the mean of u:

V_true / V_counted = deff_u = (deff_T + deff_C2)/2.  (5)

The C2 part comes from J non-local schools drawn at random, so E[deff_C2] = 1 − 1/J. Under within-school matching with equal school sizes, α_k − β_k = (φ_k − φ)/(Kφ(1 − φ)), where φ_k is school k's share matched in C2. The treated-school part is then

deff_T = n Var_k(φ_k) / (φ(1 − φ)) = 1 + (n − 1) roh_φ,  (6)

This is Kish's form for the 1/0 indicator "matched in C2". Its school mean is φ_k, and roh_φ is the intraclass correlation of the indicator among treated students of the same school (equation in Appendix A). It describes the matching indicator, not x or Y: τ² never changes it, and ICC_x, the share of the variance of x that lies between schools, changes it only when σ²_T, the variance of x among treated students, differs from 1 (Section 2.2). It is negative when the share matched in C2 is more even across schools than chance would give (Kish, 1965, p. 163). In the extreme case of equal shares, φ_k = φ, the treated-school offsets cancel and deff_T = 0. *Hypothesis 2a:* the variance of the offset error equals V_true, and deff_C2 and deff_T follow Equations 5 and 6.

If q is unbiased and normal, an interval of ±1.96 model standard errors (SE) covers with probability

coverage = 2Φ(1.96 r_SE) − 1,  (7)

where r_SE is the ratio of the root mean square SE to the empirical standard error (EmpSE). EmpSE is the standard deviation of q over the replications (Morris et al., 2019). Equation 7 treats the SE as fixed at its root mean square (derivation in Appendix A). A stronger prediction starts from a run without offsets, in which q has a known mean b and variance V₀. Adding the predicted offset bias to b and V_true (Equation 4) to V₀ gives the distribution of q with offsets. For each replication, the predicted coverage is the chance that this q falls within ±1.96 SE of 0, where SE is that replication's standard error. The prediction is the mean over replications (formula in Appendix A). *Hypothesis 2b:* coverage follows these predictions (Figures 4A and 4B).

The within- and between-imputation variances are combined through Rubin's rules, and the final estimate depends on how accurately the within-imputation variance was supplied (Wang, 2026b, Section 2.6). For this design that variance is incomplete in two ways beyond the sampling variance of the matched differences: it counts the offsets about as if deff_u were 1, and it omits a C1-reuse covariance, because a matched C1 unit's outcome enters both its T:C1 pair and the d sample. The C1-reuse standard error adds the covariance:

SE_c = √( T_Rubin + 2 n_{T:C2} s² / N_T² ),  (8)

where T_Rubin is Rubin's total variance, n_{T:C2} is as in Equation 4, and s² is the student-level variance σ²_e. The single-level study estimates it from the C1:C2 pair differences (Wang, 2026b, Appendix A, Eq. A1), and that estimate exceeds σ²_e when τ² > 0 (Appendix A). *Hypothesis 2c:* SE_c keeps coverage at .95 with student noise, school offsets and inexact twins (Figure 4C).

A second remedy addresses the school design effect by modeling the clustering of the d sample (the clustered d, Section 2.4). *Hypothesis 2d:* the clustered d model gives coverage closer to .95 than the constant d when τ² > 0 (Figure 4B).

**Aim 3: school confounding.** Let b_k be the standardized school part of x and ρ_xζ = corr(b_k, ζ_k). With within-school matching, Equation 2 gives a treated-school part of the offset bias

bias = E[ (1/K) Σ_k (φ_k − φ) ζ_k ] / (1 − φ),  (9)

where φ_k is school k's share matched in C2, φ is the mean of the φ_k, and ζ_k is the school's offset (Appendix B). In one replication, the sum divided by 1 − φ is the treated-school part of the offset error, and the bias is its mean. The weight φ_k − φ is positive for a school that sends more of its treated students to C2 than average, and negative otherwise. The weights sum to 0, so an offset shared by all schools cancels. The bias is positive when the schools with positive weights have larger offsets, and negative when they have smaller ones. With ζ_k = τ(ρ_xζ b_k + √(1 − ρ²_xζ) v_k), where v_k is the part of the offset that is unrelated to x (a standard normal draw, independent of the school's x values), only the b_k part counts: the bias is τ ρ_xζ E[(1/K) Σ_k (φ_k − φ) b_k]/(1 − φ), so ρ_xζ and σ²_T set the sign (or ρ_φζ, below).

School k's T–C1 mean gap in x is B + √ICC_x (σ_T − σ_C1) b_k, where B is the mean difference in x between the treated and C1 students overall (Section 2.2), and σ_T = √σ²_T and σ_C1 = √(2 − σ²_T) are the SDs of x in the two groups. A larger gap leaves more treated students without a local match within the caliper, so φ_k rises with b_k when σ²_T > 1 and falls when σ²_T < 1. The mean E[(1/K) Σ_k (φ_k − φ) b_k] then has the sign of σ²_T − 1 (Appendix B, Sign rule), and the bias is therefore positive when ρ_xζ > 0 and σ²_T > 1, negative when ρ_xζ > 0 and σ²_T < 1, and reversed when ρ_xζ < 0 (sign(bias) = sign(ρ_xζ)·sign(σ²_T − 1)). The bias is 0 when ρ_xζ = 0, when ICC_x = 0 or when σ²_T = 1, and its size is proportional to τ. When the offset is tied to the school's C2 share instead, with correlation ρ_φζ, the same equation gives a bias of τ·ρ_φζ·E[sd_k(φ_k)]/(1 − φ), positive when ρ_φζ > 0 (Appendix B). ρ_φζ, the correlation of a school's offset with its share matched in C2, is not roh_φ, the intraclass correlation of the indicator.

For the covariate-varying d, confounding also changes the slope. C1 students from schools with larger b_k have larger x and, when ρ_xζ > 0, larger ζ_k. Their pooled slope on x is therefore too steep. The C2 slope is not, because C2 offsets are unrelated to x. The fitted d̂₁ then has slope error

γ = E(d̂₁) − δ₁ ≈ −τ ρ_xζ √ICC_x / σ_C1,  (10)

which adds an extra bias φγΔx. The covariate-varying d removes the bias of Equation 3, but not this one (Appendix B). The Mundlak school-mean term θM_g adds a school-level covariate M_g, with coefficient θ, to the d model (Section 2.4). The slope on x is then estimated within schools, where ζ is constant, so γ ≈ 0 (Mundlak, 1978). The bias of the ATT estimate under confounding thus has two separate parts. The weight term (Equation 9) comes from which treated students go to C2, and the slope term (Equation 10) comes from the d model. The Mundlak term removes the slope term only, because the weight term is a property of the matching weights, not of the slope. A curved d(x) adds the bias of Equation 3 on top of these two, and the Mundlak term does not remove it.

Pooled matching (Section 2.4; Figure 2C) adds a third source of bias. Under pooled matching, the local-only estimate q_local, which uses only the T:C1 pairs (leg 1 in Figure 2A), with no d̂ and no T:C2 units, has bias

bias(q_local) = E[ ζ̄_{T:C1} − ζ̄(C1 matches) ] + E[ f(x_i) − f(x_c(i)) ],  (11)

an offset gap plus the mismatch in x that the caliper allows. In this expression ζ̄_{T:C1} is the mean offset of the treated students' schools, ζ̄(C1 matches) is the mean offset of the matched C1 students' schools, and f(x_c(i)) is the outcome surface at the matched C1 student's x. Under within-school matching the gap is 0. Under pooled matching, a C1 student with the same x as a treated student lies higher in its own group, so it tends to come from a school with a larger b_k and, when ρ_xζ > 0, a larger ζ_k. *Hypothesis 3:* the bias follows Equation 9 in sign (positive or negative, by the sign rule above) and size (Figure 5A). The Mundlak term removes γ (Table 4). Pooled matching leaves the gap of Equation 11, and within-school matching removes it (Figures 5C and 5D).

### 2.2 Data-generating mechanism

As students belong to schools, the covariate of a student in group g (T or C1) and school k is

x = μ_g + σ_g ( √ICC_x b_k + √(1 − ICC_x) z ),

with μ_T = B/2, μ_C1 = −B/2, so that B = 1 is the difference between the two group means, σ²_C1 = 2 − σ²_T, and b_k and z independent standard normal. The covariate x is a student-level variable such as prior achievement or SES. ICC_x is the share of the variance of x that lies between schools. Treated and local students of a school share one b_k, and each group's school part is scaled by its own σ_g, the SD of x in that group.

This is the random-intercept model x = μ_g + u_k + ε with total variance σ²_g, u_k = σ_g√ICC_x b_k and ε = σ_g√(1 − ICC_x) z (Raudenbush & Bryk, 2002, Chapter 2). So x keeps Stuart and Rubin's normal distribution in each group for every ICC_x, and ICC_x = 0 is their design.

The variable b_k is the standardized school effect on x: the deviation of the school's population mean of x from μ_g, in units of σ_g√ICC_x. The observed school mean estimates it with error. The Mundlak term (Section 2.4) uses that observed mean, as in the school-mean variables of hierarchical linear models (Raudenbush & Bryk, 2002), not b_k.

The outcome without treatment is Y = f(x) + ζ_k + e for T and C1, and Y = f(x) + d(x) + ζ_j + e for C2. The function f(x) is exp(ax) for a ≠ 0, as in Stuart and Rubin (2008, Equation B1, p. 301). For a = 0, f(x) = x, a linear surface, as in Wang (2026b), while Stuart and Rubin (2008, p. 303, note 1) kept the constant exp(0·x) = 1. The variance of the student noise e is set so that R² of f(x) against f(x) + e among C1 students equals the stated value. The school offsets are not part of that R².

The local offsets are ζ_k = τ(ρ_xζ b_k + √(1 − ρ²_xζ) v_k), with v_k independent standard normal. The non-local offsets ζ_j are independent of x. Each C2 twin comes from one of J = 5 non-local schools chosen at random, so twins share schools. With J unlimited, each twin comes from a different school, so twins share none.

The true treatment effect is 0. Treatment is unconfounded given x and the school, because T and C1 share the outcome function f(x) + ζ_k and differ only in the distribution of x.


**Main grid.** The main grid tests the estimator across Stuart and Rubin's conditions. It crosses 54 of their settings (Stuart & Rubin, 2008, Appendix B) with 64 school settings, for 3,456 settings and 500 replications each:
- **The 54 settings:** N_T = 100; N_C1/N_T = 2 or 5 (C1 students per treated student); σ²_T = .5, 1 or 1.5; a = −1, 0 or 1; δ₁ = 0, .5 or 1; δ₀ = 0.
- **The 64 school settings:** n = 10 or 20 treated students per school (K = 10 or 5); J = 5 or unlimited; ICC_x = 0 or .2; τ² = 0 or .25; within-school or pooled matching; R² = .5 or .8.

In this grid ρ_xζ = 0. A second set runs the 864 settings with ICC_x = .2 and τ² = .25 again at ρ_xζ = .5, on the same random draws. Paired differences between the two sets therefore isolate confounding. The curvature levels a = −1, 0 and 1 lie within the range −1 to 1 of Stuart and Rubin (2008, Appendix B). The single-level study used ±.5 (Wang, 2026b).

**Mechanism runs.** These runs test the prediction formulas of Section 2.1 (Equations 2–11) with 2,000 replications, so that the MCSE of coverage is about .005 per setting. They use the linear outcome (a = 0), R² = .5, δ₀ = δ₁ = 0 and within-school matching, the simplest case, in which the offsets cancel in the local pairs. Table 1 lists them:
- 432 settings cross τ² (0, .1, .25) with ρ_xζ (0, .5), ICC_x (0, .2), σ²_T (.5, 1, 1.5), N_C1/N_T (.5, 1, 2), n (10, 20) and J (5, unlimited), with N_T = 200.
- 324 settings add τ² = 1 and offsets tied to the C2 share (ρ_φζ = .5).
- 288 settings add a curved gap dq·x² with dq = .1 or .25.
- 576 settings vary n from 6 to 30 (K = 30 to 6, N_T = 180) and N_C1/N_T up to 5.
- 108 extra settings test the C1-reuse standard error. They include inexact twins, whose x is shifted at random by jit·sd(x_T)·U(−1, 1), where jit (jitter) is .2 or .5 standard deviations of x in T.

Settings at τ² = 0 and dq = 0 are shared across runs, so paired contrasts use the same draws.

**Table 1**

*Design Factors and Levels in the Two Families of Runs*

| Factor | Symbol | Main grid | Mechanism runs | Purpose |
|---|---|---|---|---|
| Treated students | N_T | 100 | 200; 180 when n varies from 6 to 30 | sample size |
| Treated students per school | n | 10, 20 | 10, 20; 6, 10, 18, 30 | school size |
| Treated schools | K = N_T/n | 10, 5 | 20, 10; 30, 18, 10, 6 | number of clusters |
| Local controls per treated student | N_C1/N_T | 2, 5 | .5, 1, 2; up to 5 when n varies | local scarcity |
| Covariate variance of T | σ²_T | .5, 1, 1.5 | .5, 1, 1.5 | sign of the offset term |
| Curvature of f | a | −1, 0, 1 | 0 | caliper mismatch |
| Slope of d | δ₁ | 0, .5, 1 | 0 | extrapolation (Aim 1) |
| Curved gap | dq | 0 | 0, .1, .25 | curved d (Aim 1) |
| Explained variance | R² | .5, .8 | .5 | noise level |
| School share of the variance of x | ICC_x | 0, .2 | 0, .2 | school part of x |
| Offset variance | τ² | 0, .25 | 0, .1, .25, 1 | size of the offsets (Aim 2) |
| Offset–covariate correlation | ρ_xζ | 0; .5 in 864 extra settings | 0, .5 | school confounding (Aim 3) |
| Offset tied to the C2 share | ρ_φζ | 0 | 0, .5 | confounding through scarcity |
| Non-local schools | J | 5, unlimited | 5, unlimited | deff_C2 |
| Matching | | within-school, pooled | within-school | offset gap (Aim 3) |
| Non-local twins | jit | exact | exact; .2, .5 in 108 settings | inexact twins |
| Settings | | 3,456 + 864 | 1,620 + 108 | |
| Replications per setting | R | 500 | 2,000 | MCSE of coverage .010 and .005 |

*Note.* Both families use δ₀ = 0 and B = 1 (Section 2.2).

### 2.3 Estimands

The primary estimand is the ATT, which is 0 in every setting. Paired contrasts on the same draws isolate one source of bias at a time: q(τ²) − q(0) for the offsets, and q(dq) − q(0) for the curved gap. The secondary estimand is the D × x slope, whose true value is δ₁; it gives the slope error γ.

### 2.4 Methods

Each treated student is matched to one C1 student by greedy nearest-neighbour matching within a caliper of 0.2 standard deviations of x in T, as in Stuart and Rubin (2008). Within-school matching restricts c(i) to student i's school. Pooled matching allows any school, so the C1 students of all schools act as one pseudoschool, a comparison group pooled from several schools (Stuart & Rubin, 2008, p. 286). The engine is the published rebuild of Stuart and Rubin's simulation (Wang, 2026a), used unchanged.

The d sample has two rows for each matched C1 student c: its own row (D = 0, in its school k) and the row of its exact C2 twin (D = 1, in a non-local school j, with the same x_c). A group g is a local school, which holds only C1 rows, or a non-local school, which holds only C2 rows, so D is a group-level variable. The d models are written in two-level form. At level 1, for student c in group g,

Y_cg = π_0g + π_1g (x_cg − x̄_T) + e_cg.

At level 2,

π_0g = γ_00 + d₀ D_g + θM_g + u_g,  π_1g = γ_10 + d₁ D_g.

M_g = x̄_g − x̄_C1 for a local school and 0 for a non-local school, where x̄_g is the mean x of the matched C1 students in school g and x̄_C1 is their mean over all schools. M_g is the observed counterpart of the school part of x; it is built from the matched C1 students. The four models are:
- **The constant d** of Stuart and Rubin: no d₁ and no u_g, fitted by ordinary least squares.
- **The clustered d:** no d₁, and u_g ~ N(0, τ²_u), a random school intercept for local and non-local schools. It is fitted by restricted maximum likelihood with lme4 (Bates et al., 2015).
- **The covariate-varying d:** d₁ is free and u_g is absent (Wang, 2026b).
- **The clustered d with D × x:** d₁ is free and u_g is random.

The **Mundlak versions** add θM_g to the two models with a free d₁ (θ = 0 otherwise; Mundlak, 1978). The estimated difference is d̂(x) = d̂₀ + d̂₁(x − x̄_T). Centring at x̄_T makes d̂₀ the C2 − C1 difference at the treated mean and does not change d̂(x), d̂₁ or γ. For a treated student i without a local match, the imputed control outcome is Ŷ_i(0) = Y_t(i) − [d̂₀ + d̂₁(x_i − x̄_T)]. The clustered versions also subtract û_j, the estimate of the random intercept u_g for the twin's school j, and add that of the treated student's school k, û_k + θ̂M_k. With exact twins, the constant d̂ is the mean pair difference and the covariate-varying d̂(x) is the least-squares line through the pair differences, so f(x) cancels in every pair of these two models. It does not cancel in the Mundlak versions, where M_g enters the C1 rows only, or in the clustered versions, which weight the schools unequally. For the clustered models, the m = 50 draws of d̂ come from a normal distribution with the covariance matrix of the restricted maximum likelihood fit, not from the scaled inverse χ² draw of the constant d (Stuart & Rubin, 2008, Appendix A, step 5, p. 300). The estimates û_g come from the d sample, so a school outside it has no estimate and gets û_g = 0, the mean of the random intercept. This applies to the school of a twin (û_j) and to a treated school without a matched C1 student (û_k, with θ̂M_k dropped from the Mundlak version).

Rubin's rules give the standard error √T_Rubin in every run. It omits the C1-reuse covariance (Section 2.1). The mechanism runs add two more:
- the C1-reuse standard error SE_c, which adds that covariance to Rubin's total variance (Equation 8);
- a percentile and normal bootstrap that resamples treated schools with replacement, as in the pairs cluster bootstrap of Cameron et al. (2008).

The local-only estimate q_local uses only the T:C1 pairs (leg 1) and no d̂. It serves Aim 3: it isolates the offset gap of pooled matching (Hypothesis 3).

### 2.5 Performance measures

For each setting and method I report the following, each with its Monte Carlo standard error (MCSE; Morris et al., 2019, Table 6). The MCSE is the sampling error of a measure that comes from running R replications, so a difference of more than about 2 MCSE is not noise:
- **Bias:** the mean of q, with MCSE SD(q)/√R.
- **The empirical standard error (EmpSE):** the SD of q.
- **r_SE:** the root mean square model standard error divided by EmpSE.
- **Coverage:** the share of 95% intervals that contain 0, with MCSE √(p(1 − p)/R).

Signed biases are reported separately by σ²_T, because the offset term changes sign at σ²_T = 1, and averaging across σ²_T would hide it.

A prediction passes in a setting when the simulated value lies within 2 MCSE of the prediction. I report the share of settings that pass. The variance identity is checked by var(q(τ²) − q(0))/mean V_true, whose MCSE applies the delta method to the per-replication terms (about .032 per setting at R = 2,000). Cell means pool settings that share their draws. Their MCSE is the standard deviation, over replications, of the mean over the cell's settings, divided by √R. The design effects deff_T, deff_C2 and deff_u are reported per setting. For the confounding runs I also report γ and the offset gap of the local pairs.

### 2.6 Coding and execution

The simulation was written in R and ran on up to 13 parallel workers. A replay of 45 settings drawn from every run, under the released engine, R 4.5.1 (R Core Team, 2025) and lme4 2.0.6 (Bates et al., 2015), reproduced every saved value exactly.
- **Seeds:** 2008 for the engine streams and 2011 for the school draws.
- **Shared draws:** every setting of a pair uses the same pre-drawn values.
- **Fit failures:** none. If a clustered model could not be fitted, the constant d would replace the clustered d, and the covariate-varying d would replace the clustered d with D × x.
- **Identity checks** (exact algebra, so any difference is rounding error):
  - The offset error of q equals the weighted sum of the offsets in Equation 2, to within 4 × 10⁻¹⁵ in every setting with τ² > 0.
  - deff_T computed from the weights equals n Var_k(φ_k)/(φ(1 − φ)), the first form in Equation 6, to within 4 × 10⁻¹⁵.

Code, settings and summary results are available at https://github.com/wangqiu-syr/sr08-cluster (v1.0.0: https://doi.org/10.5281/zenodo.25607156).

## 3. Results

Each aim is reported in the same order: bias first, then the standard error and coverage.

### 3.1 Aim 1: Bias With School Offsets

**Offsets unrelated to x add no bias.** In the main grid at δ₁ = 0, the paired bias q(τ² = .25) − q(0) is 0 within its MCSE (Figure 3A). Each value is a mean over 192 pairs of settings with shared draws:
- constant d: −0.0006, −0.0005 and −0.0006 at σ²_T = .5, 1 and 1.5;
- clustered d: −0.0006, −0.0009 and −0.0014.

The MCSEs account for the draws that the settings of a pair share: 0.0011, 0.0011 and 0.0013 for the constant d, and 0.0010, 0.0010 and 0.0011 for the clustered d. The covariate-varying d has −0.0014, −0.0016 and −0.0041 (MCSE 0.0013, 0.0016 and 0.0024). All nine values lie within 1.8 MCSE of 0 (Table 2). The mechanism runs agree: in the cells where Equation 9 predicts 0 (ρ_xζ = 0 or ICC_x = 0), the paired bias is within 2 MCSE of 0 in .949 of 672 settings. The share is .99 with school sizes from 6 to 30, and .89–.90 with school sizes of 10 and 20.

The raw bias at τ² = 0 is small but not 0: −0.002, 0.006 and 0.010 for the constant d by σ²_T. It is largest with the curved outcome (0.013 and 0.020 at a = 1, σ²_T = 1 and 1.5). It is 0.005 and 0.007 with the linear outcome, so it comes from the mismatch in x within the caliper, not from the offsets.

**A constant d̂ carries the extrapolation bias in every clustered setting.** When d changes with x, the bias of the constant d̂ follows Equation 3 (Figure 3B):
- the mean observed bias is −0.150 (MCSE 0.009) at δ₁ = .5 and −0.305 (MCSE 0.009) at δ₁ = 1, against −0.155 and −0.310 predicted;
- across the 2,304 settings, observed and predicted correlate at 0.996 and 0.999;
- the clustered d lies on the same line;
- the covariate-varying d has cell means from −0.004 to +0.006 by σ²_T (Table 2).

The clustering changes φ and Δx but not the form of the bias.

**A curved gap defeats both models in different places.** With d(x) = dq·x², both models follow their prediction formulas in every setting of Figure 3C (τ² = 0, Table 2, note c). The covariate-varying d has the smaller bias in only .44 of the settings, because its residual depends on where the T:C2 units lie relative to the d sample:
- at dq = .25 and σ²_T = .5, the bias is −0.016 for the covariate-varying d against −0.046 for the constant d;
- at σ²_T = 1.5, it is −0.406 against −0.289, and coverage falls to .32 and .27;
- the local-only estimate does not use d and is unaffected.

**Figure 3**

*Bias With School Offsets: Paired Bias, Extrapolation and a Curved Gap*

![Figure 3](figures/figure2_aim1_bias.png)

*Note.*
- A: Paired bias q(τ² = .25) − q(0) at δ₁ = 0 for the constant and the clustered d (settings and MCSE in Table 2, note a).
- B: Observed bias against −φδ₁Δx, one point for each of the 2,304 settings with δ₁ = .5 or 1 (N_T = 100 and 500 replications in each). The line marks equality. The covariate-varying d is plotted at the same prediction, and its bias stays near 0. The clustered d (crosses) lies on the constant d (dots).
- C: Paired bias q(dq) − q(0) with a curved gap (settings in Table 2, note c). The dashed lines are the prediction formulas. The clustered d is not drawn; at τ² = 0 it equals the constant d within .0003 (Table 2).
- Shapes give σ²_T in A and C: downward triangle .5, circle 1, upward triangle 1.5. Bars are ±2 MCSE; in C they are smaller than the markers.

**Table 2**

*Bias by Aim 1 Condition and σ²_T, With MCSE in Parentheses*

| Condition | σ²_T | Constant d | Covariate-varying d | Clustered d | Local only |
|---|---|---|---|---|---|
| Offsets, paired q(.25) − q(0)ᵃ | .5 | −0.0006 (0.0011) | −0.0014 (0.0013) | −0.0006 (0.0010) | — |
|  | 1 | −0.0005 (0.0011) | −0.0016 (0.0016) | −0.0009 (0.0010) | — |
|  | 1.5 | −0.0006 (0.0013) | −0.0041 (0.0024) | −0.0014 (0.0011) | — |
| δ₁ = .5ᵇ | .5 | −0.0447 (0.0145) | −0.0034 (0.0147) | −0.0457 (0.0145) | — |
|  | 1 | −0.1244 (0.0085) | 0.0014 (0.0090) | −0.1238 (0.0085) | — |
|  | 1.5 | −0.2816 (0.0052) | 0.0057 (0.0056) | −0.2803 (0.0052) | — |
| δ₁ = 1ᵇ | .5 | −0.0876 (0.0145) | −0.0037 (0.0147) | −0.0898 (0.0145) | — |
|  | 1 | −0.2540 (0.0088) | 0.0017 (0.0090) | −0.2536 (0.0089) | — |
|  | 1.5 | −0.5729 (0.0065) | 0.0057 (0.0056) | −0.5692 (0.0065) | — |
| dq = .25, paired q(dq) − q(0)ᶜ | .5 | −0.0464 (0.0004) | −0.0162 (0.0003) | −0.0466 (0.0004) | 0.0000 (0.0000) |
|  | 1 | −0.1467 (0.0007) | −0.1495 (0.0008) | −0.1467 (0.0007) | 0.0000 (0.0000) |
|  | 1.5 | −0.2887 (0.0010) | −0.4055 (0.0013) | −0.2890 (0.0010) | 0.0000 (0.0000) |

*Note.* Means over settings. MCSEs are those of the cell mean (Section 2.5).
ᵃ Main grid (N_T = 100, 500 replications), δ₁ = 0, 192 pairs of settings per σ²_T that differ only in τ²; the MCSE is that of the paired difference.
ᵇ Main grid, all 384 settings per cell (both τ², both matchings, a = −1, 0, 1). The local-only estimate does not use d̂ and is not reported here.
ᶜ Mechanism runs (N_T = 200, 2,000 replications), τ² = 0, 24 settings per σ²_T.

### 3.2 Aim 2: Variance, Standard Error and Coverage

**The offsets add the variance Equation 4 predicts.** The variance of the offset error, var(q(τ²) − q(0)), divided by mean V_true lies between 0.922 and 1.091 in every design (MCSE about .032). It is within 2 MCSE of 1 in .99, .99 and .96 of the settings of the three runs that vary τ², using each setting's own MCSE. The ratio is the same at every τ² within a design, because the paired offset errors scale with τ.

**The design effects follow Equations 5 and 6, with one exception.** With J = 5 non-local schools, deff_C2 is 0.797 on average (MCSE 0.006; range .771–.812 over 462 settings, per-setting MCSE at most .013), against 1 − 1/J = .800. With an unlimited pool it is 1.000. The design effect deff_T ranges from 0.46 to 2.00 over 924 settings (per-setting MCSE at most 0.03) and rises with the school size n and with N_C1/N_T. The identity in Equation 6 holds exactly. Kish's form, however, implies that roh_φ is the same at every n, and it is not when local controls are scarce. From n = 6 to 30, roh_φ moves:
- from −.056 to −.016 at N_C1/N_T = .5;
- from −.038 to −.003 at N_C1/N_T = 1;
- from −.012 to .010 at N_C1/N_T = 2.

At N_C1/N_T = 5 it stays between .013 and .018. The MCSE of roh_φ is at most .0007 in each cell. The rise with n is therefore real for N_C1/N_T ≤ 2, at 33 to 97 MCSE, and absent at 5, at 0.5 MCSE. A negative roh_φ means that the share matched in C2 is more even across schools than chance would give. A possible reason, untested, is that few local controls cap how low a school's share can fall.

**Coverage under Rubin's rules falls below .95, and the shortfall follows the prediction.** With offsets and no confounding (ρ_xζ = 0, ρ_φζ = 0), the constant d covers .919 to .937 at τ² > 0 in the cell means of the mechanism runs (Table 3). No cell reaches .95. Without offsets the same settings cover .915–.921, so the offsets do not cause the shortfall. It comes from the C1-reuse covariance that Rubin's standard error omits (Section 2.1). The offsets narrow it slightly, because Rubin's rules count the offset variance more fully than the rest of the variance. Each of the 600 paired settings pairs a setting with offsets with the same setting without them. The formula predicts that coverage rises with τ² in 550 of them and falls slightly in the other 50 (mean −.002). Coverage rises in 494 and falls in 97, and 9 tie. At 2 MCSE, 237 rises and 6 falls are detected, and none of the 6 falls is among the 50. The a priori prediction from the run without offsets and Equation 4 holds within 2 MCSE in .955 of 600 settings (Figure 4A). The weakest case is τ² = 1 with school sizes 10 and 20 (72 settings with N_T = 200), where .833 of settings pass and every miss lies above the prediction.

In the main grid, coverage follows Equation 7 (Figure 4B):
- the constant d has mean r_SE 0.955 and covers .934, against .937 predicted;
- the clustered d covers .940 against .944 where 0.8 ≤ r_SE ≤ 1.2;
- in the 92 settings where its r_SE exceeds 1.2, it covers .988 against .993.

The shortfall at δ₁ = 0 is a standard-error problem, not bias. **Two remedies address two different omissions.** The first omission exists without any offsets. At τ² = 0 both estimators cover about .93 in the main grid (.933 constant, .936 clustered). This shortfall is the covariance from reusing C1 units. Unlike in the single-level study, the term is not zero at δ₁ = 0 here, because the outcome has student noise (R² = .5 or .8), which a C1 unit carries into both legs. The C1-reuse standard error raises SE/EmpSE from 0.887 to 1.003, and coverage from .915 to .949, in the mechanism runs (Figure 4C). It holds with inexact twins: at jit = .2 and .5, SE/EmpSE is 1.003 and 1.004 and coverage is .950. The constant-d ratio stays at .888 and .890, against .887 with exact twins.

With offsets and no confounding, the C1-reuse standard error over-covers slightly, at .955 to .967. The cause is s². The residual variance of the d model, which this standard error uses, exceeds σ²_e by about .9τ² (0.225 at τ² = .25 and 0.90 to 0.92 at τ² = 1), while the offsets cancel in leg 1. With s² = σ²_e, coverage is .950, .951, .951 and .951 at τ² = 0, .1, .25 and 1 (MCSE .0013 to .0023), and SE/EmpSE is 1.007 to 1.013 (MCSE .006 to .010).

The second omission is the shared offsets in the d sample. The clustered d model includes them: at τ² = .25 it covers .953, against .935 for the constant d (Figure 4B). Its fit is singular in 55% of replications without offsets, where the true school variance is 0, and in 14% with them. A singular fit reduces the clustered d to the constant d.

The treated-school bootstrap covers within about one point of Rubin's rules where deff_u > 1.1. It falls to .868–.870 (MCSE .003) with six treated schools.


**Figure 4**

*Standard Errors and Coverage Under School Offsets*

![Figure 4](figures/figure3_aim2_coverage.png)

*Note.*
- A: Coverage of Rubin's rules with the constant d against the a priori prediction, which uses only the run without offsets and Equation 4. There are 600 settings with ρ_xζ = 0, ρ_φζ = 0 and τ² > 0 (N_T = 180 or 200, 2,000 replications). The line marks equality, and .955 of the settings lie within 2 MCSE of it. The grey band is ±2 × the median MCSE of one setting (.0058) around the line. The MCSE per setting is .0045 to .0065. The axes start at .90, just below the lowest value.
- B: Coverage against r_SE for the constant d (dots) and the clustered d (crosses) at δ₁ = 0, one point per setting (1,152 settings each; N_T = 100, 500 replications). The curve is 2Φ(1.96 r_SE) − 1 (Equation 7). The y-axis starts at .84, below the lowest coverage. The MCSE of one setting, √(p(1 − p)/500), is about .010 at .95 and is not drawn.
- C: Coverage of Rubin's rules with the constant d and of the C1-reuse SE (2,000 replications). Small points are settings and squares are group means. The two label rows under the axis give τ² and the twins (exact, or inexact with jit = .2 or .5). The groups are:
  - exact twins without offsets (36 settings);
  - inexact twins with jit = .2 and .5 (36 settings each);
  - exact twins with τ² = .25 and 1 (192 settings each).
- In C the grey band is .95 ± 2 MCSE for one setting, and the bars are ±2 MCSE of the group mean.

**Table 3**

*Variance Ratio, Design Effects, r_SE and Coverage by τ² and School Size, With MCSE in Parentheses*

| τ² | N_T | n | Settings | Variance ratio | deff_T | deff_C2 (J = 5) | deff_u (J = 5) | r_SE, constant d | Coverage: constant d | Clustered d | C1-reuse SE | Bootstrap |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| .1 | 200 | 10 | 36 | 1.009 (0.015) | 0.816 | 0.797 | 0.806 | 0.904 | **.922 (.003)** | **.943 (.002)** | — | **.928 (.003)** |
| .1 | 200 | 20 | 36 | 1.028 (0.016) | 0.877 | 0.798 | 0.838 | 0.893 | **.919 (.003)** | .947 (.002) | — | **.899 (.003)** |
| .25 | 200 | 10 | 36 | 1.009 (0.015) | 0.816 | 0.797 | 0.806 | 0.918 | **.926 (.003)** | *.960 (.002)* | — | **.928 (.003)** |
| .25 | 200 | 20 | 36 | 1.028 (0.016) | 0.877 | 0.798 | 0.838 | 0.903 | **.922 (.003)** | *.966 (.002)* | — | **.900 (.003)** |
| .25 | 180 | 6 | 48 | 1.003 (0.013) | 0.884 | 0.797 | 0.840 | 0.926 | **.926 (.002)** | .952 (.002) | *.955 (.002)* | **.936 (.002)** |
| .25 | 180 | 10 | 48 | 0.993 (0.014) | 0.899 | 0.796 | 0.848 | 0.915 | **.924 (.003)** | *.955 (.002)* | *.955 (.002)* | **.925 (.003)** |
| .25 | 180 | 18 | 48 | 1.011 (0.015) | 0.969 | 0.795 | 0.882 | 0.916 | **.925 (.003)** | *.964 (.002)* | *.957 (.002)* | **.906 (.003)** |
| .25 | 180 | 30 | 48 | 1.014 (0.016) | 1.036 | 0.795 | 0.915 | 0.916 | **.925 (.003)** | *.966 (.002)* | *.956 (.002)* | **.870 (.003)** |
| 1 | 200 | 10 | 36 | 1.009 (0.015) | 0.816 | 0.797 | 0.806 | 0.958 | **.937 (.002)** | *.985 (.001)* | *.967 (.002)* | **.928 (.002)** |
| 1 | 200 | 20 | 36 | 1.028 (0.016) | 0.877 | 0.798 | 0.838 | 0.933 | **.931 (.003)** | *.991 (.001)* | *.964 (.002)* | **.899 (.003)** |
| 1 | 180 | 6 | 48 | 1.003 (0.013) | 0.884 | 0.797 | 0.840 | 0.955 | **.934 (.002)** | *.974 (.001)* | *.964 (.001)* | **.936 (.002)** |
| 1 | 180 | 10 | 48 | 0.993 (0.014) | 0.899 | 0.796 | 0.848 | 0.942 | **.932 (.002)** | *.980 (.001)* | *.964 (.002)* | **.925 (.002)** |
| 1 | 180 | 18 | 48 | 1.011 (0.015) | 0.969 | 0.795 | 0.882 | 0.939 | **.932 (.002)** | *.986 (.001)* | *.964 (.002)* | **.904 (.003)** |
| 1 | 180 | 30 | 48 | 1.014 (0.016) | 1.036 | 0.795 | 0.915 | 0.934 | **.931 (.002)** | *.988 (.001)* | *.962 (.002)* | **.868 (.003)** |

*Note.* Mechanism runs, ρ_xζ = 0 and ρ_φζ = 0. Variance ratio = var(q(τ²) − q(0))/mean V_true; its MCSE applies the delta method to the per-replication terms. Values in parentheses are MCSEs of the cell mean, as in Table 2. Bold: a coverage more than 2 MCSE below .95 (intervals too narrow). Italic: a coverage more than 2 MCSE above .95 (intervals too wide). The design effect deff_T does not depend on J or τ², and deff_C2 is 1.000 with an unlimited pool, so deff_C2 and deff_u are shown at J = 5. r_SE = root mean square model SE/EmpSE for Rubin's rules with the constant d. Bootstrap: normal interval, resampling treated schools. The C1-reuse SE was not computed in the first 432 mechanism settings (—). Rows with N_T = 200 pool N_C1/N_T = .5, 1 and 2. Rows with N_T = 180 pool these three values and 5.

### 3.3 Aim 3: School Confounding

**The offset term has the predicted sign and grows with τ.** At ρ_xζ = .5 and ICC_x = .2, the paired bias of the constant d is as follows (Figure 5A; MCSE in parentheses):

| σ²_T | τ² = .1 | τ² = .25 | τ² = 1 |
|---|---|---|---|
| .5 | −0.017 (0.0006) | −0.027 (0.0009) | −0.055 (0.0018) |
| 1.5 | +0.018 (0.0005) | +0.029 (0.0008) | +0.057 (0.0017) |

The successive ratios are .63 and .50 (from the unrounded means), against the τ ratios of .63 and .50. At σ²_T = 1 the means are +.0005, +.0008 and +.0015 (MCSE .0004, .0007 and .0014), about 1.1 MCSE above 0.

When the offset is tied to the C2 share (ρ_φζ = .5), the paired bias ranges from 0.036 to 0.291 over 144 settings (per-setting MCSE at most 0.004). Its sign is right in every setting, and it is within 2 MCSE of the prediction formula in .889 of them. All the misses lie above the prediction formula; on average the observed bias exceeds it by .0016 (1.4%). Coverage of the constant d falls to .707–.916 (per-setting MCSE at most .010).

**The Mundlak term removes most of the slope error but not the offset term.** In the main grid with within-school matching, school confounding gives the covariate-varying d a slope error of γ = −0.152. The clustered version has γ = −0.073. Their biases at σ²_T = .5, 1 and 1.5 are:
- covariate-varying d: −0.038, −0.046 and −0.054;
- clustered version: −0.025, −0.023 and −0.008.

With the Mundlak term, γ averages +0.001 and 0.000 over σ²_T. By σ²_T it is −0.026 (MCSE 0.018), 0.002 (0.010) and 0.027 (0.006) for the covariate-varying d, and −0.027, 0.001 and 0.026 for the clustered version (Table 4). Without simulation noise, γ for the covariate-varying d with the Mundlak term is −0.008, +0.014 and +0.027. It rises with σ²_T, comes from the curved outcome and is 0 at a = 0. With the Mundlak term, the bias becomes 0.000 and −0.001 at σ²_T = 1. A bias that follows the sign of σ²_T − 1 remains (Figure 5B):
- −0.023 and −0.006 at σ²_T = .5 (MCSE 0.016);
- +0.050 and +0.020 at σ²_T = 1.5 (MCSE 0.007), which are 7 and 3 MCSE from 0.

Its sign pattern is that of Equation 9 where it can be told from 0. At this design Equation 9 gives −0.019, 0.000 and +0.024 (MCSE ≤ 0.0007). Adding two small parts, both measured on the same replications, gives −0.025, +0.001 and +0.052: the mismatch in x that the caliper allows in the T:C1 pairs (the second term of Equation 11, present under within-school matching too) and the extra slope bias φγΔx from the curved outcome (Equation 10). These sums are within 0.3 MCSE of the observed −0.023, 0.000 and +0.050. Equation 9 is 85% of the bias at σ²_T = .5 and about half of it at 1.5, where the curved outcome carries the rest. The paired offset term of the constant d equals Equation 9 within 2 MCSE in all 12 settings (|z| ≤ 1.56). It is smaller for the clustered version, which is consistent with its school intercepts absorbing part of ζ_k. That interpretation is untested.

**Pooled matching leaves an offset gap that no d model removes.** Under pooled matching the local-only estimate, which uses no d̂, has bias −0.079, −0.087 and −0.085 at σ²_T = .5, 1 and 1.5 (MCSE 0.015, 0.009 and 0.006; Figure 5C). Every estimator that uses d̂ inherits it, with biases from −0.05 to −0.10 at δ₁ = 0.

Over 48 pooled settings, Equation 11 splits (Figure 5D) the bias of −0.083 (MCSE 0.011) into an offset gap of −0.093 (0.004) and an x mismatch of +0.010 (0.010), which is not detected above 0. Of the gap, −0.089 (MCSE 0.002) comes through b_k. The approximation ρ_xζ·τ·√ICC_x·mean(w_i − w_c(i)), where w = (x − μ_g)/σ_g is x standardized within its group, gives −0.107 (MCSE below 0.001), with a correlation of .77 across settings. It overstates the gap by 0.014 (MCSE 0.004). A possible reason is that it ignores that pairs share schools, which future study should test.

Under within-school matching the offset gap is 0, so the local-only bias should be 0 apart from the x mismatch. It is −0.001 (MCSE 0.016) and 0.000 (0.009) at σ²_T = .5 and 1. At σ²_T = 1.5 it is +0.017 (0.005), 3.3 MCSE above 0. The same settings at ρ_xζ = 0 on the same draws give the same value, so the offsets do not cause it. It is the x mismatch of Equation 11.

**Figure 5**

*School Confounding: The Offset Term, the Slope Error and the Pooled Gap*

![Figure 5](figures/figure4_aim3_confounding.png)

*Note.*
- A: Paired bias q(τ²) − q(0) of the constant d at ρ_xζ = .5 and ICC_x = .2, by τ² (the axis is spaced by τ) and σ²_T (downward triangle .5, circle 1, upward triangle 1.5). Each point is the mean over 12 settings (N_T = 200, 2,000 replications). The dashed lines are Equation 9, computed from the same replications.
- B: Bias of the covariate-varying d and of the clustered d with D × x, without the Mundlak term (filled) and with it (open). The setting is within-school matching with ρ_xζ = .5, ICC_x = .2 and τ² = .25, with 144 settings per point (N_T = 100, 500 replications).
  - Black bars: Equation 9 at this design, from 12 settings with 2,000 replications each.
- C: Local-only bias by σ²_T under within-school matching (circles) and pooled matching (squares), with 144 settings per point (N_T = 100, 500 replications).
- D: Local-only bias under pooled matching over 48 settings (N_T = 100, 500 replications), split into the offset gap and the x mismatch of Equation 11. The two parts add up to the bias in every replication.
- Error bars are ±2 MCSE. If a bar reaches 0 or the Equation 9 line, the point is within 2 MCSE of it, and no difference is detected. If it stops short, the point lies more than 2 MCSE above or below the line, and the difference is detected.

**Table 4**

*Bias, γ and Coverage Under School Confounding, by σ²_T and Matching, With MCSE in Parentheses*

| Matching | Estimator | Bias, σ²_T = .5 | Bias, 1 | Bias, 1.5 | γ, .5 | γ, 1 | γ, 1.5 | Coverage, .5 | Coverage, 1 | Coverage, 1.5 |
|---|---|---|---|---|---|---|---|---|---|---|
| Within-school | Constant d | −0.073 (0.016) | −0.155 (0.009) | −0.279 (0.006) | — | — | — | **.906 (.007)** | **.778 (.008)** | **.490 (.005)** |
|  | Clustered d | −0.069 (0.016) | −0.155 (0.009) | −0.291 (0.006) | — | — | — | **.926 (.007)** | **.812 (.008)** | **.549 (.006)** |
|  | Covariate-varying d | −0.038 (0.016) | −0.046 (0.010) | −0.054 (0.007) | −0.177 (0.017) | −0.145 (0.009) | −0.135 (0.007) | **.932 (.007)** | **.931 (.007)** | **.940 (.005)** |
|  |   + Mundlak | −0.023 (0.016) | 0.000 (0.010) | 0.050 (0.007) | −0.026 (0.018) | 0.002 (0.010) | 0.027 (0.006) | .938 (.006) | .940 (.006) | .948 (.005) |
|  | Clustered + D × x | −0.025 (0.016) | −0.023 (0.010) | −0.008 (0.006) | −0.115 (0.016) | −0.071 (0.009) | −0.032 (0.006) | .950 (.006) | .950 (.005) | *.978 (.003)* |
|  |   + Mundlak | −0.006 (0.016) | −0.001 (0.010) | 0.020 (0.007) | −0.027 (0.018) | 0.001 (0.010) | 0.026 (0.006) | .949 (.006) | .950 (.005) | *.976 (.003)* |
|  | Local only | −0.001 (0.016) | 0.000 (0.009) | 0.017 (0.005) | — | — | — | — | — | — |
| Pooled | Constant d | −0.099 (0.015) | −0.176 (0.009) | −0.327 (0.006) | — | — | — | **.896 (.008)** | **.771 (.009)** | **.454 (.006)** |
|  | Clustered d | −0.099 (0.015) | −0.179 (0.009) | −0.333 (0.006) | — | — | — | **.900 (.008)** | **.778 (.009)** | **.487 (.007)** |
|  | Covariate-varying d | −0.078 (0.015) | −0.092 (0.009) | −0.126 (0.008) | −0.082 (0.019) | −0.101 (0.009) | −0.138 (0.007) | **.913 (.008)** | **.888 (.008)** | **.844 (.009)** |
|  |   + Mundlak | −0.074 (0.015) | −0.076 (0.009) | −0.060 (0.007) | −0.005 (0.020) | −0.024 (0.009) | −0.021 (0.006) | **.915 (.007)** | **.910 (.007)** | .941 (.005) |
|  | Clustered + D × x | −0.075 (0.015) | −0.086 (0.009) | −0.088 (0.007) | −0.044 (0.019) | −0.053 (0.008) | −0.052 (0.005) | **.916 (.007)** | **.903 (.008)** | **.936 (.006)** |
|  |   + Mundlak | −0.073 (0.015) | −0.082 (0.009) | −0.073 (0.007) | −0.005 (0.020) | −0.025 (0.009) | −0.021 (0.006) | **.917 (.007)** | **.906 (.008)** | .945 (.005) |
|  | Local only | −0.079 (0.015) | −0.087 (0.009) | −0.085 (0.006) | — | — | — | — | — | — |

*Note.* Main grid at ρ_xζ = .5, ICC_x = .2 and τ² = .25 (N_T = 100, 500 replications), 144 settings per cell. Each cell pools δ₁ = 0, .5 and 1, a = −1, 0 and 1, N_C1/N_T = 2 and 5, n = 10 and 20, J = 5 and unlimited, and R² = .5 and .8, so the constant d's bias includes the extrapolation term. γ = E(d̂₁) − δ₁ is the slope error of the D × x term, averaged over the 144 settings. Values in parentheses are MCSEs of the cell mean, as in Table 2. Bold: a coverage more than 2 MCSE below .95 (intervals too narrow). Italic: a coverage more than 2 MCSE above .95 (intervals too wide). Each + Mundlak row is the estimator in the row above with the Mundlak term θM_g added to its d model (Section 2.4). Coverage uses the standard error of Rubin's rules. The C1-reuse standard error (Equation 8) was computed only in mechanism runs (Table 3).

### 3.4 Summary

Table 5 summarizes the status of each hypothesis of Section 2.1 for each method.

**Table 5**

*Status of Each Hypothesis, by Method*

| Hypothesis | Method | Status | Evidence |
|---|---|---|---|
| 1a. Offsets unrelated to x add no bias | Constant d, clustered d, covariate-varying d | Supported | Figure 3A, Table 2 |
| 1b. Bias follows Equation 3 | Constant d, clustered d | Supported | Figure 3B, Section 3.1 |
| 1b. The covariate-varying d removes the linear part | Covariate-varying d | Supported | Figure 3B, Table 2 |
| 1b. Curved version of Equation 3 | Constant d, covariate-varying d | Supported for the formula; not supported for the covariate-varying d as a remedy | Figure 3C, Section 3.1 |
| 2a. Offset variance equals V_true | Rubin's rules, Equation 4 | Supported | Table 3, Section 3.2 |
| 2a. deff_C2 and deff_T follow Equations 5 and 6 | Rubin's rules, Equations 5 and 6 | Supported, with one exception | Table 3, Section 3.2. The exception: roh_φ rises with n when local controls are scarce. |
| 2b. Coverage follows the a priori prediction | Constant d | Supported | Figure 4A, Section 3.2 |
| 2c. SE_c keeps coverage at .95 | C1-reuse standard error | Partly supported | Figure 4C, Table 3, Section 3.2 |
| 2d. Clustered d covers closer to .95 than constant d | Clustered d, τ² ≤ .25 | Supported | Figure 4B, Table 3 |
| 2d. Clustered d covers closer to .95 than constant d | Clustered d, τ² = 1 | Not supported | Table 3 at τ² = 1, Figure 4B at τ² = 0 and .25. The clustered d is farther from .95. |
| 3. Bias follows Equation 9 in sign and size | Constant d | Supported | Figure 5A, Section 3.3 |
| 3. Bias follows Equation 9 in sign and size | Covariate-varying d with Mundlak | Partly supported | Figure 5B, Table 4, Section 3.3. Equation 9 explains part of the bias, and the x mismatch and the slope bias from the curved outcome add the rest. |
| 3. Bias follows Equation 9 in sign and size | Clustered d | Partly supported | Section 3.3. Sign as predicted, size smaller than Equation 9. |
| 3. Bias follows Equation 9 (offset tied to the C2 share) | Constant d, ρ_φζ = .5 | Partly supported | Section 3.3. Sign right in every setting, size within 2 MCSE in most. |
| 3. The Mundlak term removes γ | Covariate-varying d, clustered d with D × x | Partly supported | Table 4 for γ, Figure 5B for the bias. Average γ near 0, some left by σ²_T. |
| 3. Pooled matching leaves the gap of Equation 11 | All estimators that use d̂ | Supported | Figures 5C and 5D, Table 4, Section 3.3 |
| 3. Within-school matching removes the gap | Within-school matching | Supported | Figure 5C, Table 4, Section 3.3. The small remainder at σ²_T = 1.5 is x mismatch. |

*Note.* Supported: within 2 MCSE of the prediction, or the stated direction, in all or nearly all settings. Partly supported: it holds for some settings, for one estimator, or only in part. Not supported: the result goes against the hypothesis. Hypothesis numbers are those of Section 2.1.

## 4. Discussion and Limitations

The estimator of Stuart and Rubin (2008) was built for clustered data, but its d model and its simulation treat students as independent. Their step 7 allows a hierarchical analysis of the completed data (p. 300), which they did not study. This study shows what the clustering does to the Stuart–Rubin estimator, one leg at a time. The offsets that students share within a school cancel in the local pairs under within-school matching. They do not cancel in the two non-local legs, because those legs weight schools differently. Equation 2 gives the offset error exactly, and the rest of the results follow from it. When the matching weights are unrelated to the offsets, the offsets add only variance to the ATT estimate, which costs statistical efficiency. When the weights are related to them, through the school part of the covariate or through local scarcity, the offsets add bias, which costs statistical consistency.

**Aim 1.** Clustering does not change the form of the extrapolation bias, −φδ₁Δx, so the covariate-varying d is as necessary with schools as without them. The curved gap shows its limit: a line fitted where the local controls are does not extrapolate a curve, and with σ²_T = 1.5 it does worse than the constant d (Figure 3C). In practice, the d model is the assumption that the data at the treated units cannot check, because d is estimated where local controls exist and applied where they do not.

**Aim 2.** The variance results give a practical reading of the design effect. The design effect deff_C2 depends only on the number of non-local schools: with five schools it is .8. In contrast, deff_T depends on how unevenly local scarcity is spread across treated schools. It is below 1 when local controls are scarce everywhere, and up to 2 when they are scarce in some schools only. Kish's (1965, p. 162) form describes deff_T exactly, but the intraclass correlation of the matched-in-C2 indicator, roh_φ, is not a constant of the population. It changes with the school size when local controls are scarce. The C1-reuse standard error (Section 2.1) holds with student noise, inexact twins and, with s² = σ²_e, school offsets, which the single-level study could not test (Wang, 2026b). The C1-reuse standard error and the clustered d model address separate omissions (Section 3.2), and neither replaces the other. The treated-school bootstrap is no remedy with few schools, in line with what is known about few-cluster inference (Cameron et al., 2008).

**Aim 3.** School confounding is the most important result for practice. It acts through three channels, and each needs its own remedy:
- **Pooled matching** creates the offset gap of Equation 11 in the local pairs before d is estimated, so no model for d can repair it (Figure 5C). Within-school matching removes it, as known for within-cluster matching (Arpino & Mealli, 2011; Cannas & Arpino, 2019).
- **The slope of the covariate-varying d** is wrong because the pooled C1 slope mixes the relation within schools with the relation between schools. The Mundlak term separates the two and removes most of the error (Mundlak, 1978; Figure 5B), so the covariate-varying d needs it when the offsets track the school part of the covariate (Rubin, 1973b).
- **The matching weights** leave a bias that no model for d reaches (Equation 9). Its sign follows the sign rule (Section 2.1), so its direction can be read in advance from ρ_xζ and σ²_T − 1 (Rubin, 1973a). Where the offset is tied to local scarcity, the same mechanism gives the largest biases and the lowest coverage in the study (Section 3.3).

**In practice.** The study is a guide to design choices and checks, not a full fix. It repairs three of the problems that clustering causes: the offset gap of pooled matching, the slope error of the covariate-varying d, and the standard error that omits the C1 reuse. Two others it only shows: the bias carried by the matching weights, and a d model that is wrong where it is applied.

*What can be used now (supported by the results).*
- **Match within school first.** Pooled matching gives the local pairs an offset gap, and no d model removes it (Section 3.3).
- **Use the covariate-varying d, with the Mundlak school-mean term.** The covariate-varying d removes the −φδ₁Δx extrapolation bias. The Mundlak term removes most of the slope error when the offsets track the school part of x (Sections 3.1 and 3.3).
- **Do not use the Rubin's-rules standard error √T_Rubin as it is.** With the constant d, coverage is too low even without school offsets. The C1-reuse standard error (Equation 8) restores it without offsets. With offsets it over-covers slightly, because its s² is estimated from the C1:C2 pairs and includes the offsets when τ² > 0. With s² = σ²_e the over-coverage disappears. In real data, s² therefore has to come from a source free of school offsets. The within-school residual variance of the clustered d model is one option: with it the C1-reuse standard error covers .949 to .953 (Appendix A). The clustered d brings coverage close to the nominal level when the offset variance is small. Future study should run the clustered d together with the C1-reuse standard error (Section 3.2).
- **Do not rely on the treated-school bootstrap when there are few schools** (Section 3.2).

*What can be computed before looking at outcomes.* These follow from Equations 4 to 6 and 9. Future study should test them as a practical tool.
- **The design effect of the offsets.** τ² cancels in V_true / V_counted, and the weights α_k − β_k and α_j − β_j are known once matching is done, so deff_u can be computed right after matching. The design effect deff_C2 depends only on the number of non-local schools, and deff_T is large when local controls are scarce in only some schools (Section 3.2).
- **The observable half of the weight bias.** Both φ_k and the school mean of x, x̄_k, are observed, so the direction in which φ_k moves with the school's x can be seen. The other half, how the offsets move with the school's x, is not observed. A sensitivity check can plug in a range of slopes of the offset on x̄_k: the bias is about slope × (1/K) Σ_k (φ_k − φ) x̄_k / (1 − φ), which is Equation 9 with ζ_k replaced by slope × x̄_k. The formula holds only if the rest of the offset, ζ_k − slope × x̄_k, is unrelated to φ_k. Because x̄_k includes the school's own matched students, whose x values move φ_k directly, the check shows how the bias would change with the slope and does not estimate it. Future study should test it.

*What it cannot do.*
- The weight bias (Equation 9) can be signed from ρ_xζ and σ²_T − 1, and its size explored with the formula above, but it is not removed. It is largest when the offsets are tied to local scarcity, that is, when schools with few local controls also have unusual offsets (Section 3.3). If a few schools send most of their treated students to C2, the estimate needs caution.
- The d model cannot be checked at the treated units, and a curved gap stays unsolved (Aim 1). Reporting the constant d and the covariate-varying d estimates side by side shows how much the extrapolation does when the gap is linear. Future study should test this as a check.

**Limitations and future research.**
- **Assumptions.** The study rests on three assumptions. The first is unconfoundedness given x and the school. The second is overlap, also called common support: every treated student has comparison students at the same value of x. The local controls provide this only in part, and the non-local pool completes it. The third is a correct model for d. The second and third assumptions are linked, because a C2 outcome is usable only after d adjusts it. For treated students outside the range of the local controls, the estimate therefore rests entirely on the d model.
- **School part of x.** The school part of x is shared by the treated and local students of a school and scaled by each group's standard deviation. With a school shift equal in raw units, the T − C1 gap would not change with b_k, and the offset term of Equation 9 would not arise through the school part of x. The sign rule of Equation 9 (Appendix B) rests on this choice.
- **One level of clustering.** The design has students in schools, with no higher level, and one covariate, and the treatment is assigned within schools. The covariate is normal and the twins are mostly exact. With many covariates, the results would apply to the score being matched on. Future study should test this link.
- **The d model.** The non-local difference is linear, apart from the curved-gap runs (Figure 3C), and the covariate-varying d is correct by construction in the main grid. The study therefore says little about how the d models behave when the true difference has another form.
- **Run sizes.** The main grid (N_T = 100, 500 replications) and the mechanism runs (N_T = 180 or 200, 2,000 replications) differ in size. Their results agree in sign and pattern, not always in size.
- **Curvature.** The main grid uses three levels, a = −1, 0 and 1, within the range of Stuart and Rubin (2008, Appendix B). It omits their levels −.5 and .5, so moderate curvature is not tested.
- **Future research.** Future study should test explanations for several patterns that this study leaves open: the smaller offset term of the clustered d, the rise of roh_φ with n (Section 3.2), the slightly low a priori coverage prediction at τ² = 1 with school sizes 10 and 20, the lower share of null cells within 2 MCSE at those school sizes, and the 1.4% excess over the prediction formula when the offset is tied to the C2 share. Each pattern is reported as observed in Section 3, and none of the open explanations changes a reported result.

## 5. Conclusion

With students clustered in schools, the Stuart–Rubin estimator keeps its form. School offsets unrelated to the covariate add variance but no bias, and the C1-reuse standard error restores coverage to about .95. School confounding is the main risk. Within-school matching removes the offset gap in the local pairs, and a Mundlak term removes most of the slope error. A bias with the sign of ρ_xζ(σ²_T − 1) remains, carried by the matching weights, and no model for d removes it.

## Appendix A. Standard Errors and Design Effects

**Equation 2.** With exact twins, d̂ is the mean of Y_C2 − Y_C1 over the C1:C2 pairs. With a = 0 and δ₁ = 0, a pair difference is u + e, where u = ζ_j − ζ_k is the offset difference and e is student noise. Each T:C2 term in Equation 1 is Y_i − Y_t(i) + d̂ = −u_i + e_i + d̂. Summing over the n_{T:C2} = φN_T treated units in C2 and dividing by N_T gives the offset part −φ ū_{T:C2} + φ ū_{C1:C2} (Stuart & Rubin, 2008, steps 6–7, p. 300). Within-school matching gives Y_i − Y_c(i) = e_i − e_c(i) in leg 1, so ζ_k does not enter leg 1. Writing ū_{T:C2} = Σ_j α_j ζ_j − Σ_k α_k ζ_k, and the same for the C1:C2 pairs with β, gives Equation 2.

**Equations 4 and 5.** The offsets are independent with variance τ², so Equation 4 is the variance of the weighted sum in Equation 2. The within-imputation variance treats each student in the T:C2 and C1:C2 comparisons as having an offset of their own. A unit then counts with weight 1/n_{T:C2} (or 1/n_{C1:C2}), and the benchmark is V_counted = 2φ²τ²(1/n_{T:C2} + 1/n_{C1:C2}). Each of the two halves of V_counted, the school half and the C2 half, equals φ²τ²(1/n_{T:C2} + 1/n_{C1:C2}). The ratio of the true to the counted variance in each half is its design effect, and their mean is deff_u. Rubin's rules count less than this benchmark when schools are few, because the offsets of the matched units spread less than τ² around their mean, by the factors 1 − Σα² and 1 − Σβ². In 600 paired settings they count .84–.92 of it with J = 5 and .94–1.03 with an unlimited pool.

**C2 part.** The n_{T:C2} and n_{C1:C2} units fall in the J non-local schools with probability 1/J each. Then E(α_j − β_j)² = (1/J)(1 − 1/J)(1/n_{T:C2} + 1/n_{C1:C2}), and summing over the J schools gives E[deff_C2] = 1 − 1/J.

**Treated-school part.** With equal school sizes and within-school matching, α_k = φ_k/(Kφ) and β_k = (1 − φ_k)/(K(1 − φ)), so α_k − β_k = (φ_k − φ)/(Kφ(1 − φ)). Then Σ_k (α_k − β_k)² = Var_k(φ_k)/(Kφ²(1 − φ)²). With n_{T:C2} = Kn φ and n_{C1:C2} = Kn(1 − φ), the counted half is φ²τ²/(Knφ(1 − φ)). Their ratio is deff_T = n Var_k(φ_k)/(φ(1 − φ)). Kish (1965, p. 162, Equation 5.4.1) defines the rate of homogeneity roh through deff = 1 + roh(n − 1), where deff is the variance of a cluster sample relative to a simple random sample of the same size. For the share matched in C2, the variance of the school share φ_k relative to the binomial variance φ(1 − φ)/n is exactly this ratio, so deff_T = 1 + (n − 1)roh_φ. Kish (p. 163) gives −1/(n − 1) as the lowest possible roh, where the design effect is 0, and notes that negative values occur when cluster means are more uniform than random sorting would produce. That limit is reached when every school has the same share φ_k.

**Equation 7.** If q is unbiased and normal with standard deviation EmpSE, then Z = q/EmpSE is standard normal. The interval q ± 1.96 SE covers the true value 0 when |q| ≤ 1.96 SE, that is, when |Z| ≤ 1.96 SE/EmpSE = 1.96 r_SE. For a standard normal Z, P(|Z| ≤ c) = Φ(c) − Φ(−c) = 2Φ(c) − 1, and c = 1.96 r_SE gives Equation 7. With r_SE = 1 the coverage is .95. With r_SE = 0.887, the value for the constant d in the mechanism runs without the C1-reuse term (Section 3.2), it is .918. The formula treats the SE as fixed at its root mean square over the replications.

**Equation 8.** A C1 student matched to a treated student enters q twice: as −Y_c/N_T in leg 1 and, through d̂, with weight −φ/n_{C1:C2} in the d sample. The within-imputation variance treats the two legs as independent, so it omits the covariance. With within-school matching, Y_i − Y_c(i) does not contain ζ_k, so only student noise is shared. Summing over the n_{C1:C2} reused units gives 2 n_{C1:C2} (1/N_T)(n_{T:C2}/(N_T n_{C1:C2})) s² = 2 n_{T:C2} s²/N_T², where s² is the student variance within a school, σ²_e. The single-level study estimates s² from the C1:C2 pair differences, as RSS/[2(n_{C1:C2} − p)] with p coefficients (Wang, 2026b, Equation A1). The C1-reuse standard error of Section 3.2 uses the residual variance of the d model. Both carry the offset difference, so both exceed σ²_e when τ² > 0. With s² = σ²_e, the C1-reuse standard error covers .950 to .953. With the within-school residual variance of the clustered d model it covers .949 to .953.

**Where the terms enter Rubin's rules.** The total variance is T_Rubin = Ū + (1 + 1/m)B_Rubin (Rubin, 1996, p. 477, Equations 2.2–2.4), where Ū is the mean within-draw variance and B_Rubin the between-draw variance of q. The offsets enter T_Rubin only as student-level spread, in Ū and, through the residual variance of the d model, in B_Rubin. The C1-reuse term is the same in every draw, so adding it to each within-draw variance gives the same T_Rubin as adding it to T_Rubin after the draws are combined (Wang, 2026b, Appendix A).

**Intraclass correlation of the indicator.** Let I = 1 if a treated student is matched in C2 and 0 otherwise, so φ_k is the mean of I in school k and φ the overall mean. With n treated students per school, Var_k(φ_k) = φ(1 − φ)[1 + (n − 1)roh_φ]/n, so roh_φ = [n Var_k(φ_k)/(φ(1 − φ)) − 1]/(n − 1). This follows from Cov(I_i, I_i′) = roh_φ φ(1 − φ) for two students of the same school, so Var_k(φ_k) counts n variances and n(n − 1) covariances.

**Predicted coverage from a run without offsets.** Let b and V₀ be the mean and variance of q at τ² = 0 (Section 2.1). Increase b by the mean predicted offset bias and V₀ by the mean V_true. With SE the standard error of a replication, the predicted coverage is the mean over replications of Φ((1.96 SE − b)/√V₀) − Φ((−1.96 SE − b)/√V₀), using the increased b and V₀.

## Appendix B. Prediction Formulas for the Bias Terms

**Equation 3.** The constant d̂ is the mean of d over C1:C2, so it estimates δ₀ + δ₁x̄_{C1:C2}. The T:C2 units need δ₀ + δ₁x̄_{T:C2}. The error per unit is −δ₁Δx, and the share φ of treated units carries it. For the curved gap, replace x with x² and Δx with the difference in mean x². For the covariate-varying d, the fitted line λ₀ + λx over C1:C2 absorbs the linear part, and what is left for a T:C2 unit is −dq (x² − λ₀ − λx). The share φ of treated units carries its mean over T:C2, which gives −φ·dq·Δx² in the text.

**Equation 9.** Under within-school matching with 1:1 pairs and n treated students in each of the K treated schools, nφ_k students of school k are matched in C2 and n(1 − φ_k) locally, so φ = (1/K) Σ_k φ_k. School k has nφ_k of the Knφ T:C2 units, so α_k = φ_k/(Kφ). It has n(1 − φ_k) of the Kn(1 − φ) C1:C2 pairs, those of its matched C1 students, so β_k = (1 − φ_k)/(K(1 − φ)). Hence α_k − β_k = (φ_k − φ)/(Kφ(1 − φ)). In Equation 2 the C2 term has mean 0, because the C2 offsets are unrelated to x and so to the weights α_j − β_j. The treated-school term is φ Σ_k (α_k − β_k) ζ_k = (1/K) Σ_k (φ_k − φ) ζ_k/(1 − φ). This is the treated-school part of the offset error in one replication, and its expectation, with 1 − φ taken as fixed, is Equation 9. With ζ_k = τ(ρ_xζ b_k + √(1 − ρ²_xζ) v_k), φ_k depends only on the x values of school k, which are independent of v_k, so E[(1/K) Σ_k (φ_k − φ) ζ_k] = τ ρ_xζ E[(1/K) Σ_k (φ_k − φ) b_k]. Because the φ_k − φ sum to 0, the sum (1/K) Σ_k (φ_k − φ) ζ_k is a covariance of φ_k and ζ_k across the K schools with divisor K, so its expectation is (K − 1)/K times the covariance of φ_k and ζ_k in the population of schools. At K = 10 and K = 5 the ratio of Equation 9 values at N_T = 100 and N_T = 200 is within 1 MCSE of the factor, and so is the observed offset term, at both sizes. With ratio MCSEs of .03 to .04, departures smaller than about .08 cannot be detected.

**Sign rule.** In school k the T mean of x is μ_T + σ_T√ICC_x b_k and the C1 mean is μ_C1 + σ_C1√ICC_x b_k, so the T–C1 gap is B + √ICC_x(σ_T − σ_C1) b_k. The spread of x within a school is the same in every school, so only this gap differs between schools. With B = 1 and ICC_x ≤ .2 the gap is positive unless |b_k| exceeds 4, and a larger gap leaves more treated students outside the caliper. The mean of φ_k at a given b_k therefore rises with b_k if σ_T > σ_C1, that is σ²_T > 1, falls if σ²_T < 1, and is flat if σ²_T = 1. Because the φ_k − φ sum to 0, (1/K) Σ_k (φ_k − φ) b_k is the covariance of φ_k and b_k across the K schools. A quantity that rises with b_k has a positive covariance with it, and one that falls has a negative covariance. So E[(1/K) Σ_k (φ_k − φ) b_k] has the sign of σ²_T − 1, and by Equation 9 the bias has the sign of ρ_xζ(σ²_T − 1), with size proportional to τ. This rests on the scaling of the school part of x described in Section 2.2.

**The ρ_φζ form.** When ζ_k = τ[ρ_φζ (φ_k − φ)/sd_k(φ_k) + √(1 − ρ²_φζ) η_k], with η_k independent standard normal, (1/K) Σ_k (φ_k − φ) ζ_k has mean τ ρ_φζ sd_k(φ_k) over the η_k, where sd_k(φ_k) is the SD of φ_k across the K schools with divisor K. Equation 9 gives τ ρ_φζ E[sd_k(φ_k)]/(1 − φ).

**Equation 10.** Among matched C1 students the outcome is Y = x + ζ_k + e. The covariance of x and ζ_k is σ_C1 √ICC_x · τρ_xζ, and the variance of x among all C1 students is σ²_C1. The pooled C1 slope is therefore too large by approximately τρ_xζ √ICC_x/σ_C1. The approximation ignores that matching pulls the matched C1 values of x toward T. The C2 slope is unbiased, so d̂₁ = (C2 slope) − (C1 slope) has error γ ≈ −τρ_xζ √ICC_x/σ_C1. The T:C2 units lie Δx beyond the mean of the d sample, so this slope error adds φγΔx to the bias, as the missing slope −δ₁ adds −φδ₁Δx in Equation 3. Within a school ζ_k is constant, which is why the Mundlak term removes γ. At this design Equation 10 gives −.091, −.112 and −.158 by σ²_T, against −.177, −.145 and −.135 in Table 4, so it gives the sign and the order of magnitude. The covariance form −Cov(x, ζ_k)/Var(x) over the matched C1 students gives −.151, −.131 and −.130, within 1.6 MCSE of the table.

**Equation 11.** With x normal in each group, E(b_k | x, group g) = √ICC_x (x − μ_g)/σ_g. A C1 student and a treated student with the same x differ in b_k by √ICC_x [(x − μ_C1)/σ_C1 − (x − μ_T)/σ_T], and in ζ by τρ_xζ times that. Averaged over the treated x, whose mean is μ_T, the difference is B/σ_C1. So the offset gap is approximately −τρ_xζ √ICC_x B/σ_C1 for the pooled local pairs. The approximation ignores the caliper, which drops the treated students with no match, and it applies to the share 1 − φ of treated students in T:C1.

## Acknowledgment

The design follows Stuart and Rubin (2008). The engine is the independent rebuild of Stuart and Rubin's simulation (Wang, 2026a), used unchanged. The two corrections used as tools come from the single-level study (Wang, 2026b).

## AI assistance

Claude (Anthropic) was used as a coding and editorial assistant during code development and report preparation under the author's direction. The author designed the study, checked the results and is responsible for the content.

## References

- Arpino, B., & Mealli, F. (2011). The specification of the propensity score in multilevel observational studies. *Computational Statistics & Data Analysis, 55*(4), 1770–1780.
- Bates, D., Mächler, M., Bolker, B., & Walker, S. (2015). Fitting linear mixed-effects models using lme4. *Journal of Statistical Software, 67*(1), 1–48. https://doi.org/10.18637/jss.v067.i01
- Cameron, A. C., Gelbach, J. B., & Miller, D. L. (2008). Bootstrap-based improvements for inference with clustered errors. *The Review of Economics and Statistics, 90*(3), 414–427.
- Cannas, M., & Arpino, B. (2019). Matching with clustered data: The CMatching package in R. *The R Journal, 11*(1), 7–21.
- Kish, L. (1965). *Survey sampling*. Wiley.
- Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. *Statistics in Medicine, 38*(11), 2074–2102. https://doi.org/10.1002/sim.8086
- Mundlak, Y. (1978). On the pooling of time series and cross section data. *Econometrica, 46*(1), 69–85.
- R Core Team. (2025). *R: A language and environment for statistical computing* (Version 4.5.1). R Foundation for Statistical Computing. https://www.R-project.org/
- Raudenbush, S. W., & Bryk, A. S. (2002). *Hierarchical linear models: Applications and data analysis methods* (2nd ed.). Sage.
- Rubin, D. B. (1973a). Matching to remove bias in observational studies. *Biometrics, 29*(1), 159–183.
- Rubin, D. B. (1973b). The use of matched sampling and regression adjustment to remove bias in observational studies. *Biometrics, 29*(1), 185–203.
- Rubin, D. B. (1996). Multiple imputation after 18+ years. *Journal of the American Statistical Association, 91*(434), 473–489. https://doi.org/10.2307/2291635
- Siepe, B. S., Bartoš, F., Morris, T. P., Boulesteix, A.-L., Heck, D. W., & Pawel, S. (2024). Simulation studies for methodological research in psychology: A standardized template for planning, preregistration, and reporting. *Psychological Methods*. Advance online publication. https://doi.org/10.1037/met0000695
- Stuart, E. A., & Rubin, D. B. (2008). Matching with multiple control groups with adjustment for group differences. *Journal of Educational and Behavioral Statistics, 33*(3), 279–306. https://doi.org/10.3102/1076998607306078
- Wang, Q. (2010). *Matching for bias reduction in treatment effect estimation of hierarchically structured synthetic cohort design data* [Doctoral dissertation]. Michigan State University.
- Wang, Q. (2015). Propensity score matching on multilevel data. In W. Pan & H. Bai (Eds.), *Propensity score analysis: Fundamentals and developments* (pp. 217–235). Guilford Press.
- Wang, Q. (2026a). *Matching with local and non-local control groups: An R rebuild of Stuart and Rubin's (2008) simulation* (Version 1.1.0) [Computer software and report]. Zenodo. https://doi.org/10.5281/zenodo.24412461
- Wang, Q. (2026b). *Measurement error and local/non-local matching on group-specific Kelley scores: The Stuart–Rubin–Kelley method* (Version 1.0.0) [Computer software and report]. Zenodo. https://doi.org/10.5281/zenodo.25315818
