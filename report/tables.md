# Tables 1–4

Written by report/R/tables.R from saved results only. MCSE in parentheses. Below each table, the Note is for readers; the line "Source" is for checking. MCSEs of cell means are exact (report/R/exact_mcse.R, report/results/exact_mcse.csv), because the settings in a cell share their draws.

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

Source: the draft, Section 2.2, checked against the factor levels in the results files of both families.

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

Source: results/main_grid/summary.csv and results/mechanism/curved_gap/results.csv.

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

Source: results/mechanism/offsets, tau1_c2share and school_size/results.csv.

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

Source: results/confounding/by_s2t_ratio.csv (bias, γ) and by_setting.csv (coverage).

