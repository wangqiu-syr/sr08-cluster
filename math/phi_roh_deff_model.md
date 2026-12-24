# φ, roh_φ, Kish's design effect and deff_u = V_true / V_counted: math, formulas and code

*Justifies* φ, roh_φ, Kish's design effect and deff_u = V_true/V_counted (report Equations 4–6 and Appendix A), read from R/sr08_cluster.R (lines 82–98) and R/mechanism.R (lines 168–228). Notation as in rubin_terms_model.md (T_Rubin is Rubin's total variance).

**The case.** Within-school matching, equal school sizes (n treated students in each of K = N_T/n schools, and (N_C1/N_T)·n local controls in each), and offsets independent of x unless stated.

## 1. The share φ and the school share φ_k

**Definition.** Let I_i = 1 if treated student i has no C1 student within the caliper, and so is compared with a C2 twin; I_i = 0 if it has a C1 match. Then

  φ = (1/N_T) Σ_i I_i = n_{T:C2}/N_T,  φ_k = (1/n) Σ_{i in school k} I_i = n_{T:C2}(k)/n,  φ = (1/K) Σ_k φ_k.

Here n is the number of treated students in a school (the same in every school, so N_T = Kn), and n_{T:C2}(k) is the number of them matched in C2. Summed over schools, Σ_k n_{T:C2}(k) = n_{T:C2}. The other n_{C1:C2}(k) = n − n_{T:C2}(k) are matched in C1, and Σ_k n_{C1:C2}(k) = n_{C1:C2}.

1 − φ = n_{C1:C2}/N_T is the share matched locally (code: pct_c1). φ is defined on the C2 side because that side carries d̂: the extrapolation bias (−φδ₁Δx), the offsets that do not cancel, and the share-weighted terms of Equations 2–9 all come through the n_{T:C2} students compared with a C2 twin.

**How matching sets it.** Greedy nearest-neighbour matching without replacement, with a caliper of 0.2·sd(x_T). Each treated student searches only its own school (sr08_cluster.R, lines 82–88). I_i = 1 when every unused C1 student in the school is farther away than the caliper. So φ_k is larger in a school with:
- fewer local controls (smaller N_C1/N_T);
- a larger T − C1 gap in x, B + √ICC_x(σ_T − σ_C1)b_k (report, Section 2.1);
- treated students in a tail where C1 is thin (σ²_T > 1 widens T).

φ_k depends on x and the matching only, never on Y. So given the matches φ_k is fixed, and the offsets are the random part.

**Where it enters.** Rubin's Q in each draw is (1/N_T)[Σ_leg1 + Σ_leg2(… + d_m)], so

  q = (1 − φ)·(mean of the leg-1 differences) + φ·(mean of the leg-2 differences + d̂).

φ is the weight that the non-local comparison, and with it d̂, carries in the estimate.

*In words:* φ is the share of treated students with no local control within the caliper. These students are compared with a non-local twin, so φ is the weight that the non-local comparison and the estimated d carry in the estimate. φ_k is the same share within school k.

## 2. From φ_k to the school weights

School k's shares of the T:C2 units and of the C1:C2 pairs are

  α_k = n_{T:C2}(k)/n_{T:C2} = nφ_k/(Knφ) = φ_k/(Kφ),  β_k = (n − n_{T:C2}(k))/n_{C1:C2} = n(1 − φ_k)/(Kn(1 − φ)) = (1 − φ_k)/(K(1 − φ)),

so

  α_k − β_k = [φ_k(1 − φ) − φ(1 − φ_k)]/(Kφ(1 − φ)) = (φ_k − φ)/(Kφ(1 − φ)).

q is the estimate of the ATT. The treated-school offsets add to it (rubin_terms_model.md, Section 2)

  Δq_T = φ Σ_k (α_k − β_k) ζ_k = Σ_k (φ_k − φ) ζ_k / (K(1 − φ)) = [(1/K) Σ_k (φ_k − φ) ζ_k]/(1 − φ).

Δq_T is a piece of the estimate, in outcome units, not a variance.

**What the sum is.** It is computed in one data set, over the K pairs (φ_k, ζ_k). Because Σ_k(φ_k − φ) = 0, it equals (1/K)Σ_k (φ_k − φ)(ζ_k − ζ̄), the covariance of φ_k and ζ_k across the K schools. It is one number per data set, and it changes from data set to data set because the offsets do. So Δq_T is a random error of the estimate: its mean over replications is a bias, and its variance adds to the variance of q.

**Its sign.** The deviations φ_k − φ sum to 0, so some schools are above φ and some below. The sum is > 0 when schools with larger offsets tend to have shares above φ, and < 0 when they tend to be below. Neither sign is built in. When ζ_k is unrelated to φ_k, the sign changes at random from data set to data set and the mean is 0.

**The equal-share case.** If φ_k = φ in every school, every weight is 0 and Δq_T = 0 in every data set: the treated-school offsets cancel exactly, with no bias and no variance (deff_T = 0 and roh_φ = −1/(n − 1), Section 3). Only the non-local part remains.

**Why.** School k's offset ζ_k is in each of its n_{T:C2}(k) T:C2 students, where it is added. It is also in each of its n − n_{T:C2}(k) C1 students of the d sample, where d̂ subtracts it. A school whose share equals φ subtracts exactly what it adds, so its offset cancels. Only departures φ_k − φ leave offsets in q.

**One quantity, two roles: its mean and its variance.**

*Mean: the bias of Equation 9 (Aim 3).* E[Δq_T] = E[(1/K) Σ_k (φ_k − φ) ζ_k]/(1 − φ). It is not 0 only when a school's offset is related to its C2 share. The design has two routes.
- Through b_k (ρ_xζ ≠ 0). b_k is generated with the data, but it then acts twice. It shifts the school's x, and when σ²_T ≠ 1 it changes the school's T − C1 gap, B + √ICC_x(σ_T − σ_C1)b_k, and with it φ_k. It also shifts the school's offset: ζ_k = τ(ρ_xζ b_k + √(1 − ρ²_xζ) v_k), with v_k independent of everything else (sr08_cluster.R, line 77). So b_k is a common cause of φ_k and ζ_k, and, because v_k is unrelated to the matching,

  E[(1/K) Σ_k (φ_k − φ) ζ_k] = τ · ρ_xζ · E[(1/K) Σ_k (φ_k − φ) b_k].

  ρ_xζ is therefore not the sum but one of three factors: τ = √τ², the SD of the offsets (τ² = Var(ζ_k)); ρ_xζ = corr(b_k, ζ_k), how closely the offsets follow b_k; and (1/K) Σ_k (φ_k − φ) b_k, how closely the C2 share follows b_k through matching. The last factor is 0 when σ²_T = 1 or ICC_x = 0, positive when σ²_T > 1 and negative when σ²_T < 1 (report, Appendix B, sign rule).
- Directly (ρ_φζ ≠ 0). ζ_k = τ[ρ_φζ(φ_k − φ)/sd_k(φ_k) + √(1 − ρ²_φζ) η_k], with η_k independent standard normal, gives (1/K) Σ_k (φ_k − φ) ζ_k a mean of τ ρ_φζ sd_k(φ_k) over the η_k, positive when ρ_φζ > 0 (report, Appendix B; mechanism.R, lines 71–72, 246–248).

*Variance: the design effect (Aim 2).* With ρ_xζ = 0 and ρ_φζ = 0, ζ_k is unrelated to φ_k, so E[Δq_T] = 0, and given the matches

  Var(Δq_T) = τ²Σ_k(φ_k − φ)²/(K(1 − φ))² = τ²V_φ/(K(1 − φ)²),  with V_φ = (1/K)Σ_k(φ_k − φ)².

That variance equals φ²τ²·base·deff_T (Section 5.4).

**Four look-alike quantities.** ρ_φζ and roh_φ are different; the code calls ρ_φζ r_pi.

| Symbol | What it is | Level | Set or computed | Role |
|---|---|---|---|---|
| (1/K) Σ_k (φ_k − φ) ζ_k | the C2 share's departure from φ times the offset, averaged over the K schools of one data set | school | computed | the quantity in Equation 9 |
| ρ_xζ | corr(b_k, ζ_k): the offsets follow the school part of x | school | design factor (0, .5) | one route to Equation 9 (and Equation 10) |
| ρ_φζ | corr(φ_k, ζ_k) by construction: the offsets follow the school's C2 share | school | design factor (0, .5), applied after matching | the other route to Equation 9 |
| roh_φ | corr(I_i, I_i′) for two treated students of one school | pairs of students in a school | computed; it results from matching, with no offsets involved | deff_T (Aim 2) |

How they are related. (1/K) Σ_k (φ_k − φ) ζ_k is the one quantity that enters the bias. ρ_xζ and ρ_φζ are the two ways the design makes its mean differ from 0, and roh_φ sets how far the shares spread:
- ρ_xζ route, through b_k: E[(1/K) Σ_k (φ_k − φ) ζ_k] = τ·ρ_xζ·E[(1/K) Σ_k (φ_k − φ) b_k] (above). ρ_xζ is one step removed from the sum.
- ρ_φζ route, direct. R/mechanism.R standardizes the shares across schools, z_k = (φ_k − φ)/sd_k(φ_k) with the population SD (lines 127–131), and sets ζ_k = τ[ρ_φζ z_k + √(1 − ρ²_φζ) η_k] (lines 246–248, with ρ_xζ = 0). Then E[(1/K) Σ_k (φ_k − φ) ζ_k] = τ·ρ_φζ·sd_k(φ_k), that is SD × SD × correlation, so ρ_φζ is the correlation inside Equation 9 itself.
- roh_φ sets the size of the ρ_φζ route. Since sd_k(φ_k)² = V_φ = [φ(1 − φ)/n][1 + (n − 1)roh_φ] = φ(1 − φ)deff_T/n (Section 3), the ρ_φζ bias is about τ·ρ_φζ·√(φ·deff_T/(n(1 − φ))). When every school has the same share (roh_φ = −1/(n − 1)), sd_k(φ_k) = 0 and there is nothing for the offsets to follow: no bias.

**How ICC_x enters, in the same way as in Cov(x, ζ_k).** For reference; the full version, with a simulation check, is gamma_eq10.md, Section 5.
- Equation 10's covariance. x_ik = μ_C1 + σ_C1√ICC_x b_k + σ_C1√(1 − ICC_x) z_ik, and ζ_k = τ(ρ_xζ b_k + √(1 − ρ²_xζ) v_k). Only the b_k-with-b_k term survives, so Cov(x, ζ_k) = σ_C1√ICC_x · τρ_xζ, exactly. By the law of total covariance, the within-school part of x adds nothing, because ζ_k is constant within a school. Checked by simulation: .1117 against .1118 at σ²_T = 1.
- Equation 9's sum has the same shape, with b_k as the common cause: (how far φ_k moves per unit of b_k) × τρ_xζ. A school's C2 share depends on b_k only through its T − C1 gap, B + √ICC_x(σ_T − σ_C1)b_k, because b_k shifts the T and C1 means of a school and leaves their within-school spreads alone. To first order, with f(gap) the C2 share as a function of the gap,

  E[(1/K) Σ_k (φ_k − φ) ζ_k] ≈ τρ_xζ · √ICC_x (σ_T − σ_C1) · f′(B) · (K − 1)/K.

  f′(B) > 0 is how fast the share rises with the gap under the caliper and greedy matching. It has no closed form here, and this line is a first-order reading, untested.
- So ICC_x enters both as √ICC_x, the SD of the school part of x in units of σ_g. In Equation 10 it multiplies σ_C1, the school part of one group. In Equation 9 it multiplies σ_T − σ_C1, the difference between the school parts of the two groups. That is why Equation 9 vanishes at σ²_T = 1 and Equation 10 does not.

**Toy example.** K = 4, n = 10, φ_k = .2, .3, .4, .5, so φ = .35. The weights (φ_k − φ)/(K(1 − φ)) = (φ_k − .35)/2.6 are −.058, −.019, +.019 and +.058. A school at .35 would have weight 0.

*In words:* A school's offset enters the estimate through its students matched in C2 and is removed through its C1 students in the d sample. The two cancel when the school's share matched in C2 equals the overall share. So only schools whose share departs from φ leave their offset in the estimate, with weight (φ_k − φ)/(K(1 − φ)).

## 3. roh_φ, the intraclass correlation of "matched in C2"

**Definition.** For two different treated students i ≠ i′ in the same school, roh_φ is the correlation of I_i and I_i′. A 0/1 indicator has variance φ(1 − φ), so one such pair has covariance

  Cov(I_i, I_i′) = roh_φ · φ(1 − φ).

The school sum Σ_i I_i has n variances and n(n − 1) pair covariances (ordered pairs i ≠ i′), so Var(Σ_i I_i) = nφ(1 − φ) + n(n − 1)·roh_φ·φ(1 − φ). Dividing by n², the school mean has variance

  Var(φ_k) = (1/n²)[n·φ(1 − φ) + n(n − 1)·roh_φ·φ(1 − φ)] = [φ(1 − φ)/n]·[1 + (n − 1) roh_φ].

Putting the observed spread across schools, V_φ, in place of Var(φ_k) and solving:

  roh_φ = [n V_φ/(φ(1 − φ)) − 1]/(n − 1)  (report, Appendix A).

This is the ANOVA form of the intraclass correlation, with population divisors. In each replication the total variance of I splits exactly as

  φ(1 − φ) = V_φ + (1/K)Σ_k φ_k(1 − φ_k),

between schools plus within schools: φ_k(1 − φ_k) is the variance of I inside school k, averaged over the K schools. (Proof: (1/K)Σ_k φ_k(1 − φ_k) = φ − (1/K)Σ_k φ_k² = φ − (V_φ + φ²).)

**Not the ICC of x or of Y.** roh_φ is the ICC of the 0/1 indicator I, which matching creates. It is not ICC_x and not the ICC of Y. τ² never changes it, because φ_k does not depend on Y. ICC_x changes it only indirectly: when σ²_T ≠ 1, b_k moves the school's T − C1 gap and so φ_k (Section 2).

**Link to the propensity score** (interpretation, not tested). With one covariate, the within-school propensity score e_k(x) = P(T | x, school k) is a function of x. I_i = 1 where no unused C1 student lies near x_i, that is, where C1 is thin relative to T, which is where e_k(x_i) is near 1. So P(I_i = 1 | x_i, school k) rises with e_k(x_i), modified by the caliper, the order of greedy matching and controls already used. φ_k is then about the share of school k's treated students in its region of poor overlap, and roh_φ measures how much the need for non-local controls clusters by school:
- positive when schools differ in their propensity model (some schools with fewer local controls, or a wider T − C1 gap through b_k);
- near 0 when all schools share one model and differ only by chance;
- negative in some runs (Section 3, "In the runs"); the report's possible reason, untested, is that few local controls cap how low a school's share can fall.

The relation runs one way: the propensity score, with the matching rules, sets I_i and so roh_φ; roh_φ does not determine the propensity score. Arpino and Mealli (2011) discuss cluster-level terms in the propensity score. Cannas and Arpino (2019) match within clusters first and across clusters for the rest, the same two steps as local and non-local matching here. Both are in the report's references.

**Range.**
- roh_φ = 0: V_φ = φ(1 − φ)/n, the spread that independent coin flips with probability φ would give ("chance").
- roh_φ < 0: the shares are more even than chance. The lowest value is −1/(n − 1), when every school has the same share (V_φ = 0; Kish, 1965, p. 163).
- roh_φ = 1: every school is all or nothing (φ_k = 0 or 1), and V_φ = φ(1 − φ).

**Toy example** (Section 2): V_φ = (.15² + .05² + .05² + .15²)/4 = .0125. Chance would give .35 × .65/10 = .02275. So roh_φ = (10 × .0125/.2275 − 1)/9 = (.549 − 1)/9 = −.050: more even than chance.

**In the runs.** roh_φ = (mean deff_T − 1)/(n − 1) per setting. It ranges from −.056 to +.018, is negative when N_C1/N_T ≤ 1, and rises with n when N_C1/N_T ≤ 2 (report, Section 3.2).

*In words:* roh_φ measures how much the treated students of one school resemble each other in being matched in C2. It is 0 when the shares vary across schools as much as chance would make them vary, negative when they are more even than chance, and positive when some schools have many students matched in C2 and others few.

## 4. Kish's design effect

**Kish's definition.** deff is the variance of an estimate under the actual design divided by its variance under a simple random sample of the same number of elements. For a mean from clusters of equal size b, with rate of homogeneity roh (Kish, 1965, p. 162, Equation 5.4.1, as the report cites it):

  deff = 1 + roh (b − 1).

**Reading (b − 1)·roh.** Each element has b − 1 others in its cluster, each correlated with it at roh. The variance of a cluster mean counts b variances and b(b − 1) such covariances, so it is (σ²/b)[1 + (b − 1)roh], as in Section 3. Equivalently, a cluster of b elements carries the information of b/[1 + (b − 1)roh] independent elements. Here b = n and roh = roh_φ.

In surveys roh > 0, because elements of one cluster are alike. A cluster sample then carries less information than a simple random sample, and deff > 1. With roh < 0, deff < 1.

**Here.** The elements are the treated students, the clusters are the schools (b = n), and the variable is I_i. The design effect of the school mean of I is

  deff_T = n V_φ/(φ(1 − φ)) = V_φ / [φ(1 − φ)/n] = 1 + (n − 1) roh_φ  (report, Equation 6),

that is, the observed spread of the school shares over the spread that chance would give. Section 5 shows that this same ratio is the design effect of the treated-school offsets in q. So Kish's formula, written for the indicator I, gives the offset variance ratio. That is why roh_φ, and not the ICC of x or of Y, sets deff_T.

**Why deff_T can be below 1 here.** In surveys clusters are alike, so roh > 0. Here matching within schools can make the shares more even than chance (roh_φ < 0). The report names a possible reason, untested: few local controls cap how low a school's share can fall.

*In words:* Kish's design effect compares the variance of an estimate with its variance under simple random sampling of the same size, and equals 1 + (n − 1)·roh for clusters of size n. Here it is applied to the indicator "matched in C2": roh_φ < 0 means the share matched in C2 is more even across schools than chance would give, so deff_T < 1.

## 5. deff_T, deff_C2 and their mean, deff_u = V_true / V_counted

**Names.** V_true is the variance that the offsets actually add to q. V_counted is the offset variance that Rubin's rules count (Section 5.2). The u in deff_u is the report's u = ζ_j − ζ_k, the offset difference of a pair (report, Appendix A, Equation 2), so deff_u is the design effect of the mean offset difference.

**Order.** The parts come first in this file: deff_T is defined in Section 4 (Kish's form), and Section 5.3 shows that each part is the true-over-counted ratio of one half and that deff_u is their mean. The report states deff_u first (Equation 5) because it is the one number that sets the shortfall of the standard error, and so coverage. The parts explain it.

### 5.1 V_true

From Section 2 and its non-local counterpart, the offsets add to q

  Δq = Δq_T + Δq_C2 = φ Σ_k (α_k − β_k) ζ_k − φ Σ_j (α_j − β_j) ζ_j.

On shared draws, the report measures Δq, approximately, as q(τ²) − q(0), the "offset error".

With the matches fixed and the offsets independent with variance τ²,

  V_true = φ²τ² [ Σ_k (α_k − β_k)² + Σ_j (α_j − β_j)² ]  (Equation 4).

It is the variance that the offsets actually add to q over repeated draws of the offsets, given the matches.

*In words:* V_true is the variance that the school offsets add to the estimate, given who is matched where.

### 5.2 V_counted

**Why "counted".** T_Rubin is built from student-level spreads: the spread of the treated-minus-twin differences (in Ū) and, through the residual variance s² of the d model, the spread of the d draws (in B_Rubin; rubin_terms_model.md, Section 1). A school's offset shows up there only as part of each student's spread. So Rubin's rules count each offset as if it were that student's own, unrelated to the schoolmates' offsets.

**The benchmark.** Keep the matches and the three legs; in leg 1 the offsets still cancel. Now suppose that in every T:C2 pair and every C1:C2 pair, each student carried an offset of their own, drawn independently with variance τ², instead of sharing the school's. Each pair difference then carries u = ζ − ζ′, with variance 2τ², independent across pairs. Then

  Var(φ ū_{T:C2}) = 2φ²τ²/n_{T:C2},  Var(φ ū_{C1:C2}) = 2φ²τ²/n_{C1:C2},  V_counted = 2φ²τ² (1/n_{T:C2} + 1/n_{C1:C2}) = 2φ²τ²·base,

with base = 1/n_{T:C2} + 1/n_{C1:C2}. This counterfactual, each student with an offset of their own, plays the role of Kish's simple random sample of the same size. It is not the "pooled" design: in the report, pooled means matching T to C1 across schools.

**What T_Rubin counts.** The benchmark is not exactly what Rubin's rules count. rubin_terms_model.md, Section 5.2, finds that T_Rubin counts a share-weighted version, (C1), smaller by the factors (1 − Σα²) and (1 − Σβ²). It equals the benchmark only with many treated and many non-local schools. Tested on 600 paired settings: (C1) holds within about 2%; with J = 5, T_Rubin counts .84–.92 of the benchmark (counted_variance_check.md).

**Sources.**
- Kish (1965, p. 162): deff = variance under the actual design over the variance under a simple random sample of the same size. With the benchmark as denominator, V_true/V_counted is Kish's design effect.
- Skinner (1989): the misspecification effect, meff = true variance over the expected value of a variance estimator that assumes independence. With what T_Rubin counts, (C1), as denominator, the ratio is Skinner's meff. The two agree when the numbers of schools are large.
- Rubin's rules: Rubin (1987); the report cites Rubin (1996).
- The split into two halves (Section 5.3) needs no source. It is algebra: if V_true = A + B and V_counted = a + b, then V_true/V_counted = [a/(a + b)]·(A/a) + [b/(a + b)]·(B/b), a weighted mean of the two ratios, with equal weights here because a = b.

Skinner, C. J. (1989). Introduction to Part A. In C. J. Skinner, D. Holt, & T. M. F. Smith (Eds.), *Analysis of complex surveys* (pp. 23–58). Chichester: Wiley. (Pages 23–58 match the reference list of a 2016 *Journal of Official Statistics* article; the page of the meff definition within the chapter is not confirmed.)

*In words:* V_counted is the offset variance that Rubin's rules count. They treat each student's offset as the student's own, so V_counted is what the offsets would add if each student in the C2 comparisons had an offset of their own. It is the benchmark for the design effect.

### 5.3 Two halves, two design effects

Split V_counted into a treated-school half and a non-local half, each φ²τ²·base. Divide each part of V_true by its half:

  deff_T = Σ_k (α_k − β_k)²/base,  deff_C2 = Σ_j (α_j − β_j)²/base,

  Var(Δq_T) = φ²τ²·base·deff_T,  Var(Δq_C2) = φ²τ²·base·deff_C2,

  V_true = φ²τ²·base·(deff_T + deff_C2), so V_true/V_counted = (deff_T + deff_C2)/2 = deff_u  (Equation 5).

This is an identity, by the definitions. Each part is the true-over-counted ratio of its half.

### 5.4 deff_T

From Section 2, Σ_k(α_k − β_k)² = Σ_k(φ_k − φ)²/(Kφ(1 − φ))² = V_φ/(Kφ²(1 − φ)²). With n_{T:C2} = Knφ and n_{C1:C2} = Kn(1 − φ), base = 1/(Knφ(1 − φ)). So

  deff_T = [V_φ/(Kφ²(1 − φ)²)]·Knφ(1 − φ) = n V_φ/(φ(1 − φ)) = 1 + (n − 1) roh_φ  (Equation 6).

It is exact for equal school sizes and within-school matching. In the saved runs, D (= S_T/base) and D_eq (= nV_φ/(φ(1 − φ))) agree exactly. Observed: 0.46 to 2.00.

### 5.5 deff_C2

Each C2 twin's school is drawn uniformly and independently from the J schools (sr08_cluster.R, line 93). Given n_{C1:C2} and n_{T:C2}, the counts are multinomial, so E α_j = E β_j = 1/J, Var(α_j) = (1/J)(1 − 1/J)/n_{T:C2} and Var(β_j) = (1/J)(1 − 1/J)/n_{C1:C2}. The two sets are independent, so

  E Σ_j (α_j − β_j)² = Σ_j [Var α_j + Var β_j] = (1 − 1/J)(1/n_{T:C2} + 1/n_{C1:C2}),  so E[deff_C2] = 1 − 1/J.

- J = ∞: every twin has its own school, so Σ_j(α_j − β_j)² = n_{T:C2}/n_{T:C2}² + n_{C1:C2}/n_{C1:C2}² = base exactly, and deff_C2 = 1.
- J = 5: .80 expected; observed .797 (range .771–.812).
- Why it is below 1: a non-local school's offset enters with a minus sign through its T:C2 twins and with a plus sign through its C1:C2 twins (via d̂). When one school holds both kinds of twin, part of its offset cancels, as for the treated schools in Section 2.
- Caveat: under (C1), T_Rubin also counts about 1 − 1/J for this part (rubin_terms_model.md, Section 5.3; tested with (C1) in counted_variance_check.md).

### 5.6 Example

From Table 3 (N_T = 200, n = 10, J = 5): deff_T = .816 and deff_C2 = .797, so deff_u = .806. The offsets add about 19% less variance than they would if every student had an offset of its own. Under (C1), the ratio to what T_Rubin counts would be about .92. As a ratio of means it is .85–.86, against .84 predicted (counted_variance_check.md, Result 3).

*In words:* The design effect deff_u compares the variance that school offsets add to the estimate with the variance they would add if each student had an offset of its own. It averages two parts. The treated-school part, deff_T, depends on how unevenly the share matched in C2 is spread across schools, through roh_φ. The non-local part, deff_C2, is 1 − 1/J on average, because a non-local school that holds twins of both kinds partly cancels its own offset.

## 6. Code (quoted; only comments shortened)

**Matching and φ,** R/sr08_cluster.R, lines 82–88:

```r
cal <- caliper_sd * sd(xt)                                   # caliper 0.2 sd(x_T)
if (isTRUE(s$within)) {
  m <- rep(NA_integer_, Nt)
  for (k in seq_len(K)) { it <- which(skt == k); ic <- which(skc == k)
    if (length(ic)) m[it] <- ic[greedy_caliper(xt[it], xc[ic], cal)] }
} else m <- greedy_caliper(xt, xc, cal)
has1 <- !is.na(m); kc <- m[has1]; nk <- length(kc); nu <- sum(!has1)   # I_i = !has1; n1 = nk, n2 = nu
```

**Shares, design effects and variances,** R/mechanism.R, lines 169, 184–186, 194–195, 200–204 and 223–224:

```r
pi <- nu / Nt                                                     # phi
nT_k <- tabulate(skt, K); nu_k <- tabulate(skt[tv], K); pi_k <- nu_k / nT_k   # phi_k
a_k <- if (nu) nu_k / nu else numeric(K)                          # alpha_k
b_k <- if (nk) tabulate(skc[kc], K) / nk else numeric(K)          # beta_k (code b_k: a share, not the school part of x)
c_j <- if (nu) tabulate(sch2[iv], J2) / nu else numeric(J2)       # alpha_j
e_j <- if (nk) tabulate(sch2[iw], J2) / nk else numeric(J2)       # beta_j
base <- if (nu && nk) 1 / nu + 1 / nk else NA_real_
S_T <- sum((a_k - b_k)^2); S_C2 <- sum((c_j - e_j)^2)
var_pi_k <- mean((pi_k - pi)^2)                                   # V_phi
D_eq <- if (nu && nk) s$n * var_pi_k / (pi * (1 - pi)) else NA_real_   # Equation 6
D = S_T / base, D2 = S_C2 / base                                  # deff_T, deff_C2
V_true = pi^2 * s$tau2 * (S_T + S_C2), V_counted = pi^2 * 2 * s$tau2 * base   # Equations 4, 5
```

**roh_φ,** per setting: roh = (mean(D) − 1)/(n − 1).

Note on code names: in R/mechanism.R, b_k is β_k, a school's share of the C1:C2 pairs. It is not the school part of x, which the report calls b_k.
