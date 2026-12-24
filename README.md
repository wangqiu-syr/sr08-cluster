# The Stuart–Rubin Estimator for Clustered Data: R Code and an ADEMP Simulation Study

**Report:** *Local/Non-Local Matching with Clustered Data: Extending the Stuart–Rubin Design to Schools*

Qiu Wang, Syracuse University · Version 1.0.1 · December 2026 · DOI [10.5281/zenodo.25607155](https://doi.org/10.5281/zenodo.25607155) · **[Read the report](report/report.md)** ([PDF](report/report.pdf))

![R 4.5.1](https://img.shields.io/badge/R-4.5.1-276DC3?logo=r&logoColor=white)
![Study design: ADEMP](https://img.shields.io/badge/study_design-ADEMP-5B3A8C)
[![Code license: MIT](https://img.shields.io/badge/code-MIT-2E7D32)](LICENSE)
[![Report license: CC BY 4.0](https://img.shields.io/badge/report-CC_BY_4.0-A0522D)](LICENSE-report)

This repository is the replication package for the report. It has two parts:

- **The code.** R code that extends Stuart and Rubin's (2008) matching estimator to students clustered in schools, with four models for the local/non-local difference and three standard errors. It runs on simulated data and is not a package for your own data. The engine is the checked rebuild of their simulation, [sr08-replication v1.1.0](https://github.com/wangqiu-syr/sr08-replication) (Wang, 2026a; https://doi.org/10.5281/zenodo.24412461), used unchanged.
- **The study.** A simulation study of that estimator, structured by ADEMP: aims, data-generating mechanism, estimands, methods and performance measures. The [report](report/report.md) has the design, the results and the discussion. This README says how to reproduce the numbers in it.

**Go to:** [Key findings](#key-findings) · [In practice](#in-practice) · [Results](#results) · [Study design](#study-design) · [Reproduce](#reproduce) · [How to cite](#how-to-cite)

## Key findings

Stuart and Rubin (2008) match treated students to local controls first. Students with no close local match get a match from a non-local pool, with an adjustment d for the local/non-local difference. Their estimator treats students as independent. This study asks what happens when students come from schools, and schools differ in their outcomes.

- 🟢 **School differences alone do not bias the estimate.** If they are unrelated to the covariate, they add noise, not bias.
- 🟢 **Match within schools.** When school differences are related to the covariate, matching across schools (pooled matching) leaves a bias in the local pairs that no model for d removes. Matching within schools removes this part of the bias.
- 🟡 **The usual standard error is too small.** It ignores that local controls are used twice, so even when the estimate is unbiased, 95% intervals cover only about 92% to 94%. A corrected standard error brings coverage back to about 95%, if its variance estimate leaves out the school differences.
- 🟡 **The model for d matters.** If d changes with the covariate, a constant d gives a biased estimate. Letting d vary with the covariate fixes this when the change is linear, but not when it is curved.
- 🔴 **School confounding is the main risk.** When school differences are related to the covariate, some bias can remain even after matching within schools. A school-mean (Mundlak) term improves the model for d but does not remove this bias.

🟢 good news · 🟡 needs a correction · 🔴 not solved

## In practice

The study is a guide to design choices and checks, not a full fix. A researcher with clustered data and a non-local pool can proceed in this order. Section numbers are those of the [report](report/report.md).

1. **Design.** Match within school first, and send to the non-local pool only the treated students who have no local match in their own school (Section 3.3). Pooled matching creates an offset gap in the local pairs that no d model removes.
2. **Before looking at the outcomes.** From the matches alone, compute each school's share φ_k matched in C2, and from the weights the design effect deff_u (Equations 4 to 6). If a few schools send most of their treated students to C2, expect a bias carried by the matching weights (Equation 9) and read the result with that in mind. To see how large it could be, plug a range of slopes of the offset on the school mean of x, x̄_k, into bias ≈ slope × (1/K) Σ_k (φ_k − φ) x̄_k / (1 − φ). This holds only if the rest of the offset, ζ_k − slope × x̄_k, is unrelated to φ_k. Because x̄_k includes the school's own matched students, whose x values move φ_k directly, the check shows how the bias would change with the slope and does not estimate it. This check was not tested.
3. **Estimation.** Use the covariate-varying d, and add the Mundlak school-mean term when the offsets may track the school part of x (Sections 3.1 and 3.3). Report the constant-d estimate beside it. A large difference means that the extrapolation is doing real work. This was not tested as a check.
4. **Standard errors.** Use the C1-reuse standard error, not Rubin's rules alone, with an s² free of school offsets. The within-school residual variance of the clustered d model is one option: with it the C1-reuse standard error covers .949 to .953 (Appendix A). The clustered d is the other remedy, and the two were not run together. With few schools, do not use the treated-school bootstrap (Section 3.2).
5. **What stays open.** The bias carried by the matching weights can be signed from ρ_xζ and σ²_T − 1, but not removed. A d model that is wrong where it is applied, as with a curved gap, cannot be detected from the data at the treated units (Section 4, Aim 1).

## Results

Status of each hypothesis, by method (Table 5 of the [report](report/report.md)). Figures, tables, equations and sections are those of the report. Symbols are defined in Section 2 of the report. MCSE = Monte Carlo standard error.

| Hypothesis | Method | Status | Evidence |
|---|---|---|---|
| 1a. Offsets unrelated to x add no bias | Constant d, clustered d, covariate-varying d | ✅ Supported | Figure 3A, Table 2 |
| 1b. Bias follows Equation 3 | Constant d, clustered d | ✅ Supported | Figure 3B, Section 3.1 |
| 1b. The covariate-varying d removes the linear part | Covariate-varying d | ✅ Supported | Figure 3B, Table 2 |
| 1b. Curved version of Equation 3 | Constant d, covariate-varying d | ✅ Supported for the formula; ❌ not supported for the covariate-varying d as a remedy | Figure 3C, Section 3.1 |
| 2a. Offset variance equals V_true | Rubin's rules, Equation 4 | ✅ Supported | Table 3, Section 3.2 |
| 2a. deff_C2 and deff_T follow Equations 5 and 6 | Rubin's rules, Equations 5 and 6 | ✅ Supported, with one exception | Table 3, Section 3.2. The exception: roh_φ rises with n when local controls are scarce. |
| 2b. Coverage follows the a priori prediction | Constant d | ✅ Supported | Figure 4A, Section 3.2 |
| 2c. SE_c keeps coverage at .95 | C1-reuse standard error | 🔶 Partly supported | Figure 4C, Table 3, Section 3.2 |
| 2d. Clustered d covers closer to .95 than constant d | Clustered d, τ² ≤ .25 | ✅ Supported | Figure 4B, Table 3 |
| 2d. Clustered d covers closer to .95 than constant d | Clustered d, τ² = 1 | ❌ Not supported | Table 3 at τ² = 1, Figure 4B at τ² = 0 and .25. The clustered d is farther from .95. |
| 3. Bias follows Equation 9 in sign and size | Constant d | ✅ Supported | Figure 5A, Section 3.3 |
| 3. Bias follows Equation 9 in sign and size | Covariate-varying d with Mundlak | 🔶 Partly supported | Figure 5B, Table 4, Section 3.3. Equation 9 explains part of the bias, and the x mismatch and the slope bias from the curved outcome add the rest. |
| 3. Bias follows Equation 9 in sign and size | Clustered d | 🔶 Partly supported | Section 3.3. Sign as predicted, size smaller than Equation 9. |
| 3. Bias follows Equation 9 (offset tied to the C2 share) | Constant d, ρ_φζ = .5 | 🔶 Partly supported | Section 3.3. Sign right in every setting, size within 2 MCSE in most. |
| 3. The Mundlak term removes γ | Covariate-varying d, clustered d with D × x | 🔶 Partly supported | Table 4 for γ, Figure 5B for the bias. Average γ near 0, some left by σ²_T. |
| 3. Pooled matching leaves the gap of Equation 11 | All estimators that use d̂ | ✅ Supported | Figures 5C and 5D, Table 4, Section 3.3 |
| 3. Within-school matching removes the gap | Within-school matching | ✅ Supported | Figure 5C, Table 4, Section 3.3. The small remainder at σ²_T = 1.5 is x mismatch. |

*Note.* Supported: within 2 MCSE of the prediction, or the stated direction, in all or nearly all settings. Partly supported: it holds for some settings, for one estimator, or only in part. Not supported: the result goes against the hypothesis. Hypothesis numbers are those of Section 2.1 of the report.

## Study design

The study follows the ADEMP structure (Morris et al., 2019; Siepe et al., 2024). This is Figure 1 of the report, where the symbols are defined.

<p align="center"><img src="report/F0_simulation_flowchart.png" width="620" alt="Flowchart of the simulation design in five parts: aims, data-generating mechanism, estimands, methods and performance measures"></p>

## Repository layout

<details>
<summary>Show the files and folders</summary>

```
README.md                 this file: the replication guide
CITATION.cff              citation metadata
LICENSE                   MIT, for the code
LICENSE-report            CC BY 4.0, for the report text and figures
R/
  sr08_appendixB.R        the Stuart–Rubin engine, sr08-replication v1.1.0, unchanged
  sr08_cluster.R          clustered data, estimators and standard errors; main grid and confounding grid
  mechanism.R             mechanism runs: offsets, τ² = 1 and offsets tied to the C2 share,
                          curved gap, school size; exact identities
  c1_reuse.R              C1-reuse standard error, exact and inexact twins
results/
  main_grid/              summary.csv, rse_by_setting.csv, meta.rds, progress.log
  confounding/            summary.csv, by_setting.csv, by_s2t_ratio.csv, meta.rds, progress.log
  mechanism/              offsets/, tau1_c2share/, curved_gap/, school_size/: each with
                          results.csv, predictions.csv, meta.rds, logs/main.log
  c1_reuse/               summary.csv
  c1_reuse_inexact/       summary.csv
checks/                   pooled_gap.R, pooled_gap.csv: the offset gap under pooled matching
report/
  report.md               the study
  report.pdf              the same report as a PDF
  tables.md               Tables 1–4, written by report/R/tables.R
  F0_simulation_flowchart.py, F0_simulation_flowchart.png    Figure 1
  figures/                figure1_anatomy … figure4_aim3_confounding (.png, .pdf): Figures 2–5
  R/                      style.R, tables.R, fig1.R–fig4.R, exact_mcse.R, coverage_direction.R
  results/                exact_mcse.csv, figure2_numbers.csv to figure4_numbers.csv,
                          coverage_by_tau2.csv, coverage_direction.csv, pooled48_split.csv, row10_by_s2t.csv, row10_K_factor.csv
math/                     derivations of the prediction formulas, each opening with what it justifies,
                          with their check scripts; results/ holds the check outputs
```

The figure files are numbered one behind the report, because Figure 1 is the flowchart.

</details>

## Computational requirements

<details>
<summary>Show software, runtime, seeds, storage and the engine check</summary>

- **Software.** R 4.5.1 on Windows, with lme4 2.0.6 (Bates et al., 2015) for the clustered estimators and R's Cairo devices for the figures (png and cairo_pdf, Arial for the text and the plotmath symbols). The engine uses base R and the bundled `parallel` package only. pbkrtest is needed only for the Kenward–Roger option (`sr08_cluster.kr = TRUE`), which the saved runs did not use. Figure 1 is drawn with Python 3 and matplotlib.
- **Runtime.** Main grid (3,456 settings, 500 replications) about 9 hours on 13 workers; school-confounding grid (864 settings, 500 replications) about 3 hours on 13 workers; mechanism runs (1,620 settings, 2,000 replications) about 13 hours in all (offsets 3.9 h on 13 workers; τ² = 1 and C2 share 2.2 h, curved gap 2.2 h and school size 4.7 h on 9 workers each); C1-reuse runs (108 settings, 2,000 replications) about 25 minutes on 2 workers. With the replications on disk, each report script takes seconds, and `report/R/exact_mcse.R` about 2 minutes.
- **Randomness.** Seed 2008 (L'Ecuyer-CMRG) for the engine's draws and streams, and 2011 for the new draws of the clustered design. The data draws are common to all settings, and each base setting has its own stream for the imputations, so any setting can be replayed alone and settings of a pair share their random draws.
- **Storage.** The per-replication files (`results/<run>/reps/`, about 1.4 GB in all) are not posted; a rerun regenerates them from the fixed seeds. The shipped summaries rebuild Tables 1–4 and Figures 2–4. Figure 5, the exact MCSEs, the coverage files, the pooled-gap check and the math checks need the replications.
- **Engine check.** `R/sr08_appendixB.R` is sr08-replication v1.1.0, byte-identical (SHA-256 68889FA6A667EA8A4F59C15F293D73E421F9F7AE8060E130EE38EA91C815AF63). With no clustering, the clustered code reproduces the engine exactly (`Rscript R/sr08_cluster.R s1`). The exact identities of the report, including Equation 2, hold to within 4 × 10⁻¹⁵ in the full runs (`Rscript R/mechanism.R identities` is a short check). A saved setting of each run, replayed with this code, reproduces its saved replications (identical, or equal to 10⁻¹²).

</details>

## Reproduce

From the repository root, in this order:

```sh
# 1. Code checks (minutes)
Rscript R/sr08_cluster.R s1               # the clustered code reproduces the engine with no clustering
Rscript R/mechanism.R identities          # exact identities, including Equation 2

# 2. Simulation runs (rerunning skips settings already on disk, then rebuilds the summary)
Rscript R/sr08_cluster.R full             # main grid: 3,456 settings × 500 -> results/main_grid/
Rscript R/sr08_cluster.R full_rho         # school confounding: 864 × 500 -> results/confounding/
Rscript R/mechanism.R offsets             # offsets: 432 × 2,000 -> results/mechanism/offsets/
Rscript R/mechanism.R tau1_c2share 9      # τ² = 1 and offsets tied to the C2 share: 324 × 2,000
Rscript R/mechanism.R curved_gap 9        # curved gap: 288 × 2,000
Rscript R/mechanism.R school_size 9       # school sizes 6 to 30: 576 × 2,000
Rscript R/c1_reuse.R full                 # C1-reuse SE, exact twins: 36 designs × 2,000 (needs the offsets run)
Rscript R/c1_reuse.R inexact 2            # C1-reuse SE, inexact twins: 36 designs × 2 gaps × 2,000

# 3. Run summaries
Rscript R/mechanism.R report offsets      # also: report tau1_c2share, report school_size, report3 curved_gap
Rscript R/c1_reuse.R report               # also: Rscript R/c1_reuse.R report_inexact

# 4. Tables, figures and checks of the report
Rscript checks/pooled_gap.R               # offset gap under pooled matching -> checks/pooled_gap.csv and report/results/pooled48_split.csv
Rscript report/R/exact_mcse.R             # exact MCSEs -> report/results/exact_mcse.csv
Rscript report/R/tables.R                 # Tables 1–4 -> report/tables.md
Rscript report/R/fig1.R                   # Figure 2; fig2.R, fig3.R and fig4.R give Figures 3 to 5
Rscript report/R/coverage_direction.R     # report/results/coverage_by_tau2.csv, coverage_direction.csv
python report/F0_simulation_flowchart.py  # Figure 1

# 5. Checks of the prediction formulas
Rscript math/counted_variance_check.R results/mechanism math/results
Rscript math/coverage_direction_check.R results/mechanism math/results/coverage_direction_settings.csv
Rscript math/gamma_eq10.R
Rscript math/cov_x_zeta_check.R
```

- **Workers.** `full_rho` takes the number of workers from the environment variable `SR08_WORKERS` (default: cores − 1). The mechanism runs take it as the second argument (default 4); `offsets` uses cores − 1.
- **Inputs.** `report/R/tables.R` and `fig1.R`–`fig3.R` run from the shipped files. `fig4.R`, `exact_mcse.R`, `coverage_direction.R`, `checks/pooled_gap.R` and the first two math checks need the replications of step 2. `gamma_eq10.R` and `cov_x_zeta_check.R` need nothing.
- **Shipped as inputs.** `results/main_grid/rse_by_setting.csv`, `results/confounding/by_setting.csv` and `by_s2t_ratio.csv` are summaries of the saved runs, and `report/results/row10_by_s2t.csv` (read by `fig4.R`) and `row10_K_factor.csv` (the (K − 1)/K factor of Appendix B, with exact MCSEs) are summaries of the saved runs; no script in this repository writes them.

Rerunning a report script rewrites its output with the same values; the PDF figures differ only in their embedded date.

## Names in the code

<details>
<summary>Show code names and report symbols</summary>

| Code | Report |
| --- | --- |
| M | J, the number of non-local schools |
| J | m, the number of imputations (50) |
| rho | ρ_xζ |
| r_pi | ρ_φζ |
| s2t | σ²_T |
| tau2 | τ² |
| pi, pi_k | φ, φ_k |
| v_k (comments) | ζ_k |
| lam (lam7, lam8) | θ, the Mundlak coefficient |

</details>

## Related repositories

The single-level study of the two tools used here (the covariate-varying d and the C1-reuse standard error) is [sr08-kelley-method](https://github.com/wangqiu-syr/sr08-kelley-method) (Wang, 2026b; https://doi.org/10.5281/zenodo.25315817, all versions).

## Acknowledgment

The design follows Stuart and Rubin (2008). The engine is the independent rebuild in sr08-replication; no code from the original 2009 program is used or redistributed here.

## AI assistance

Code, documentation and analyses were developed with Claude (Anthropic) as a coding assistant, under the author's direction. The author designed the study, checked the results and is responsible for the content.

## How to cite

Report and code: Wang, Q. (2026). *Local/Non-Local Matching with Clustered Data: Extending the Stuart–Rubin Design to Schools* (Version 1.0.1) [Computer software and report]. Zenodo. https://doi.org/10.5281/zenodo.25607155 (all versions)

Please also cite Stuart and Rubin (2008), the engine and the single-level study:

> Stuart, E. A., & Rubin, D. B. (2008). Matching with multiple control groups with adjustment for group differences. *Journal of Educational and Behavioral Statistics, 33*(3), 279–306. https://doi.org/10.3102/1076998607306078
>
> Wang, Q. (2026a). *Matching with local and non-local control groups: An R rebuild of Stuart and Rubin's (2008) simulation* (Version 1.1.0) [Computer software and report]. Zenodo. https://doi.org/10.5281/zenodo.24412461
>
> Wang, Q. (2026b). *Measurement error and local/non-local matching on group-specific Kelley scores: The Stuart–Rubin–Kelley method* (Version 1.0.0) [Computer software and report]. Zenodo. https://doi.org/10.5281/zenodo.25315818 (all versions: https://doi.org/10.5281/zenodo.25315817)

## License

Code: MIT ([LICENSE](LICENSE)). Report text and figures: CC BY 4.0 ([LICENSE-report](LICENSE-report)).
