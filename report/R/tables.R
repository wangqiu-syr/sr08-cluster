# tables.R: Tables 1-4 as markdown (report/tables.md). Reads saved results only.
# MCSEs of cell means now come from report/results/exact_mcse.csv (run exact_mcse.R first).
source("report/R/style.R")
rd <- function(f) read.csv(paste0(RES, f))
v4 <- rd("main_grid/summary.csv"); rse <- rd("main_grid/rse_by_setting.csv")
s1 <- rd("mechanism/offsets/results.csv"); s2 <- rd("mechanism/tau1_c2share/results.csv"); s3 <- rd("mechanism/curved_gap/results.csv"); s4 <- rd("mechanism/school_size/results.csv")
v5s <- rd("confounding/by_setting.csv"); v5 <- rd("confounding/by_s2t_ratio.csv"); v5 <- v5[v5$table == "s2t", ]
b <- function(x, m, d = 3) sprintf("%s (%s)", fz(x, d), formatC(m, format = "f", digits = d))         # bias (MCSE)
p <- function(x, m, d = 3) sprintf("%s (%s)", fp(x, d), sub("^0", "", formatC(m, format = "f", digits = d)))  # proportion (MCSE)
lab <- function(x) sub("\\.?0+$", "", fp(x, 2))   # .5, 1, 1.5, .1, .25
mcm <- function(m) sqrt(sum(m^2)) / length(m)
mcp <- function(pp, R) sqrt(sum(pp * (1 - pp) / R)) / length(pp)
## bold when more than 2 MCSE from the target
bf <- function(s, x, m, t) if (x < t - 2 * m) paste0("**", s, "**") else if (x > t + 2 * m) paste0("*", s, "*") else s   # bold below, italic above
bv <- function(x, m) b(x, m)                      # variance ratio, not flagged
pcv <- function(x, m) bf(p(x, m), x, m, .95)     # coverage, target .95
L <- character(); add <- function(...) L <<- c(L, ...)
add("# Tables 1–4", "", "Written by report/R/tables.R from saved results only. MCSE in parentheses. Below each table, the Note is for readers; the line \"Source\" is for checking. MCSEs of cell means are exact (report/R/exact_mcse.R, report/results/exact_mcse.csv), because the settings in a cell share their draws.", "")

## Table 1 -------------------------------------------------------------------------------------------
add("**Table 1**", "", "*Design Factors and Levels in the Two Families of Runs*", "",
"| Factor | Symbol | Main grid | Mechanism runs | Purpose |", "|---|---|---|---|---|",
"| Treated students | N_T | 100 | 200; 180 when n varies from 6 to 30 | sample size |",
"| Treated students per school | n | 10, 20 | 10, 20; 6, 10, 18, 30 | school size |",
"| Treated schools | K = N_T/n | 10, 5 | 20, 10; 30, 18, 10, 6 | number of clusters |",
"| Local controls per treated student | N_C1/N_T | 2, 5 | .5, 1, 2; up to 5 when n varies | local scarcity |",
"| Covariate variance of T | σ²_T | .5, 1, 1.5 | .5, 1, 1.5 | sign of the offset term |",
"| Curvature of f | a | −1, 0, 1 | 0 | caliper mismatch |",
"| Slope of d | δ₁ | 0, .5, 1 | 0 | extrapolation (Aim 1) |",
"| Curved gap | dq | 0 | 0, .1, .25 | curved d (Aim 1) |",
"| Explained variance | R² | .5, .8 | .5 | noise level |",
"| School share of the variance of x | ICC_x | 0, .2 | 0, .2 | school part of x |",
"| Offset variance | τ² | 0, .25 | 0, .1, .25, 1 | size of the offsets (Aim 2) |",
"| Offset–covariate correlation | ρ_xζ | 0; .5 in 864 extra settings | 0, .5 | school confounding (Aim 3) |",
"| Offset tied to the C2 share | ρ_φζ | 0 | 0, .5 | confounding through scarcity |",
"| Non-local schools | J | 5, unlimited | 5, unlimited | deff_C2 |",
"| Matching | | within-school, pooled | within-school | offset gap (Aim 3) |",
"| Non-local twins | jit | exact | exact; .2, .5 in 108 settings | inexact twins |",
"| Settings | | 3,456 + 864 | 1,620 + 108 | |",
"| Replications per setting | R | 500 | 2,000 | MCSE of coverage .010 and .005 |", "",
"*Note.* Both families use δ₀ = 0 and B = 1 (Section 2.2).", "",
"Source: the draft, Section 2.2, checked against the factor levels in the results files of both families.", "")

## Table 2 -------------------------------------------------------------------------------------------
key <- c("d1", "ratio", "s2t", "a", "n", "M", "icc_x", "within", "r2")
P <- merge(v4[v4$d1 == 0 & v4$tau2 == 0, ], v4[v4$d1 == 0 & v4$tau2 == .25, ], by = key, suffixes = c("0", "1"))
row2 <- function(lab, s, cells) sprintf("| %s | %s | %s |", lab, s, paste(cells, collapse = " | "))
add("**Table 2**", "", "*Bias by Aim 1 Condition and σ²_T, With MCSE in Parentheses*", "",
"| Condition | σ²_T | Constant d | Covariate-varying d | Clustered d | Local only |", "|---|---|---|---|---|---|")
for (s in c(.5, 1, 1.5)) { q <- P[P$s2t == s, ]
  cells <- c(b(mean(q$bias_sr081 - q$bias_sr080), xmc(item = "offset_pair", est = "sr08", s2t = s), 4),
             b(mean(q$bias_sr08x1 - q$bias_sr08x0), xmc(item = "offset_pair", est = "sr08x", s2t = s), 4),
             b(mean(q$bias_clus1 - q$bias_clus0), xmc(item = "offset_pair", est = "clus", s2t = s), 4), "—")
  add(row2(if (s == .5) "Offsets, paired q(.25) − q(0)ᵃ" else "", lab(s), cells)) }
for (d in c(.5, 1)) for (s in c(.5, 1, 1.5)) { q <- v4[v4$d1 == d & v4$s2t == s, ]
  cells <- c(b(mean(q$bias_sr08), xmc(item = "d1", est = "sr08", d1 = d, s2t = s), 4), b(mean(q$bias_sr08x), xmc(item = "d1", est = "sr08x", d1 = d, s2t = s), 4),
             b(mean(q$bias_clus), xmc(item = "d1", est = "clus", d1 = d, s2t = s), 4), "—")
  add(row2(if (s == .5) paste0("δ₁ = ", lab(d), "ᵇ") else "", lab(s), cells)) }
for (s in c(.5, 1, 1.5)) { q <- s3[s3$tau2 == 0 & s3$dq == .25 & s3$s2t == s, ]
  xq <- function(e) xmc(item = "dq", est = e, dq = .25, s2t = s)
  cells <- c(b(mean(q$pbias_sr08), xq("sr08"), 4), b(mean(q$pbias_sr08x), xq("sr08x"), 4), b(mean(q$pbias_clus), xq("clus"), 4), b(mean(q$pbias_local), xq("local"), 4))
  add(row2(if (s == .5) "dq = .25, paired q(dq) − q(0)ᶜ" else "", lab(s), cells)) }
add("", "*Note.* Means over settings. MCSEs are those of the cell mean (Section 2.5).",
"ᵃ Main grid (N_T = 100, 500 replications), δ₁ = 0, 192 pairs of settings per σ²_T that differ only in τ²; the MCSE is that of the paired difference.",
"ᵇ Main grid, all 384 settings per cell (both τ², both matchings, a = −1, 0, 1). The local-only estimate does not use d̂ and is not reported here.",
"ᶜ Mechanism runs (N_T = 200, 2,000 replications), τ² = 0, 24 settings per σ²_T.", "",
"Source: results/main_grid/summary.csv and results/mechanism/curved_gap/results.csv.", "")

## Table 3 -------------------------------------------------------------------------------------------
nul <- function(d) d[d$rho == 0 & d$r_pi == 0 & d$tau2 > 0, ]
T3 <- rbind(cbind(nul(s1), NT = 200), cbind(nul(s2), NT = 200), cbind(nul(s4), NT = 180))
add("**Table 3**", "", "*Variance Ratio, Design Effects, r_SE and Coverage by τ² and School Size, With MCSE in Parentheses*", "",
"| τ² | N_T | n | Settings | Variance ratio | deff_T | deff_C2 (J = 5) | deff_u (J = 5) | r_SE, constant d | Coverage: constant d | Clustered d | C1-reuse SE | Bootstrap |",
"|---|---|---|---|---|---|---|---|---|---|---|---|---|")
g3 <- unique(T3[, c("tau2", "NT", "n")]); g3 <- g3[order(g3$tau2, -g3$NT, g3$n), ]
for (i in seq_len(nrow(g3))) { q <- T3[T3$tau2 == g3$tau2[i] & T3$NT == g3$NT[i] & T3$n == g3$n[i], ]; q5 <- q[q$M == 5, ]
  x3 <- function(e, st) xmc(item = "t3", est = e, stat = st, tau2 = g3$tau2[i], NT = g3$NT[i], n = g3$n[i])
  add(sprintf("| %s | %d | %d | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s |", lab(g3$tau2[i]), g3$NT[i], g3$n[i], nrow(q),
    bv(mean(q$var_ratio), x3("sr08", "var_ratio")), formatC(mean(q$deff_T), format = "f", digits = 3), formatC(mean(q5$deff_C2), format = "f", digits = 3),
    formatC(mean(q5$deff_u), format = "f", digits = 3), formatC(mean(q$rse_sr08), format = "f", digits = 3),
    pcv(mean(q$cover_sr08), x3("sr08", "cover")), pcv(mean(q$cover_clus), x3("clus", "cover")), if (anyNA(q$cover_c)) "—" else pcv(mean(q$cover_c), x3("se_c", "cover")), pcv(mean(q$cover_boot), x3("boot", "cover")))) }
add("", "*Note.* Mechanism runs, ρ_xζ = 0 and ρ_φζ = 0. Variance ratio = var(q(τ²) − q(0))/mean V_true; its MCSE applies the delta method to the per-replication terms. Values in parentheses are MCSEs of the cell mean, as in Table 2. Bold: a coverage more than 2 MCSE below .95 (intervals too narrow). Italic: a coverage more than 2 MCSE above .95 (intervals too wide). The design effect deff_T does not depend on J or τ², and deff_C2 is 1.000 with an unlimited pool, so deff_C2 and deff_u are shown at J = 5. r_SE = root mean square model SE/EmpSE for Rubin's rules with the constant d. Bootstrap: normal interval, resampling treated schools. The C1-reuse SE was not computed in the first 432 mechanism settings (—). Rows with N_T = 200 pool N_C1/N_T = .5, 1 and 2. Rows with N_T = 180 pool these three values and 5.", "",
"Source: results/mechanism/offsets, tau1_c2share and school_size/results.csv.", "")

## Table 4 -------------------------------------------------------------------------------------------
est <- c(sr08 = "Constant d", clus = "Clustered d", sr08_x = "Covariate-varying d", sr08_xm = "  + Mundlak", clus_x = "Clustered + D × x", clus_xm = "  + Mundlak", local = "Local only")
add("**Table 4**", "", "*Bias, γ and Coverage Under School Confounding, by σ²_T and Matching, With MCSE in Parentheses*", "",
"| Matching | Estimator | Bias, σ²_T = .5 | Bias, 1 | Bias, 1.5 | γ, .5 | γ, 1 | γ, 1.5 | Coverage, .5 | Coverage, 1 | Coverage, 1.5 |", "|---|---|---|---|---|---|---|---|---|---|---|")
for (w in c(TRUE, FALSE)) for (e in names(est)) { cells <- character()
  x4 <- function(st, s) xmc(item = "v5", est = e, stat = st, within = w, s2t = s)
  for (s in c(.5, 1, 1.5)) { r <- v5[v5$within == w & v5$est == e & v5$level == s, ]; cells <- c(cells, b(r$bias, x4("bias", s))) }
  for (s in c(.5, 1, 1.5)) { r <- v5[v5$within == w & v5$est == e & v5$level == s, ]; cells <- c(cells, if (is.na(r$slope_err)) "—" else b(r$slope_err, x4("gamma", s))) }
  for (s in c(.5, 1, 1.5)) { q <- v5s[v5s$within == w & v5s$est == e & v5s$s2t == s, ]
    cells <- c(cells, if (all(is.na(q$cover))) "—" else pcv(mean(q$cover), x4("cover", s))) }
  add(sprintf("| %s | %s | %s |", if (e == "sr08") (if (w) "Within-school" else "Pooled") else "", est[e], paste(cells, collapse = " | "))) }
add("", "*Note.* Main grid at ρ_xζ = .5, ICC_x = .2 and τ² = .25 (N_T = 100, 500 replications), 144 settings per cell. Each cell pools δ₁ = 0, .5 and 1, a = −1, 0 and 1, N_C1/N_T = 2 and 5, n = 10 and 20, J = 5 and unlimited, and R² = .5 and .8, so the constant d's bias includes the extrapolation term. γ = E(d̂₁) − δ₁ is the slope error of the D × x term, averaged over the 144 settings. Values in parentheses are MCSEs of the cell mean, as in Table 2. Bold: a coverage more than 2 MCSE below .95 (intervals too narrow). Italic: a coverage more than 2 MCSE above .95 (intervals too wide). Each + Mundlak row is the estimator in the row above with the Mundlak term θM_g added to its d model (Section 2.4). Coverage uses the standard error of Rubin's rules. The C1-reuse standard error (Equation 8) was computed only in mechanism runs (Table 3).", "",
"Source: results/confounding/by_s2t_ratio.csv (bias, γ) and by_setting.csv (coverage).", "")
writeLines(L, paste0(SR, "report/tables.md"), useBytes = FALSE)
cat(L, sep = "\n")