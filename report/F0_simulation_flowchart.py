import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
plt.rcParams["font.family"]="Liberation Sans"
plt.rcParams["mathtext.fontset"]="custom"; plt.rcParams["mathtext.rm"]="Liberation Sans"; plt.rcParams["mathtext.it"]="Liberation Sans:italic"; plt.rcParams["mathtext.bf"]="Liberation Sans:bold"; plt.rcParams["mathtext.default"]="regular"
import re
# real sub- and superscripts (mathtext, same Liberation Sans as the text); one pass, longest token first
TOK={"√ICC_x b_k":r"$\sqrt{ICC_x}\,b_k$","√(1 − ICC_x)":r"$\sqrt{1 - ICC_x}$",
 "σ²_T":r"$\sigma^2_T$","ρ_xζ":r"$\rho_{x\zeta}$","ρ_φζ":r"$\rho_{\varphi\zeta}$","N_C1/N_T":r"$N_{C1}/N_T$","N_T":r"$N_T$",
 "ICC_x":r"$ICC_x$","deff_C2":r"$deff_{C2}$","deff_T":r"$deff_T$","deff_u":r"$deff_u$","r_SE":r"$r_{SE}$",
 "b_k":r"$b_k$","ζ_k":r"$\zeta_k$","μ_g":r"$\mu_g$","σ_g":r"$\sigma_g$","τ²":r"$\tau^2$","R²":r"$R^2$","x²":r"$x^2$",
 "δ₀":r"$\delta_0$","δ₁":r"$\delta_1$","θM_g":r"$\theta M_g$"}
PAT=re.compile("|".join(re.escape(k) for k in sorted(TOK,key=len,reverse=True)))
def M(t): return PAT.sub(lambda m:TOK[m.group(0)],t)
W,H=6.5,8.3
fig=plt.figure(figsize=(W,H)); ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(0,H); ax.axis("off")
FS=8.2
def band(y0,y1,col,title):
    ax.add_patch(Rectangle((0.05,y0),0.09,y1-y0,color=col,lw=0))
    ax.text(0.22,y1-0.05,title,fontsize=9.5,fontweight="bold",color=col,va="top")
def box(x,y,w,h,ec,fc,lines,bold0=True,dash=False):
    ax.add_patch(Rectangle((x,y),w,h,ec=ec,fc=fc,lw=0.9,ls="--" if dash else "-"))
    yy=y+h-0.09-0.10
    for i,l in enumerate(lines):
        ax.text(x+0.09,yy,M(l),fontsize=FS,va="baseline",fontweight="bold" if (i==0 and bold0) else "normal")
        yy-=0.158
def arrow(x,y0,y1):
    ax.add_patch(FancyArrowPatch((x,y0),(x,y1),arrowstyle="-|>",mutation_scale=9,color="#333",lw=0.9))
X0,R=0.22,6.42
# A
SH=0.5
cA="#444444"; band(6.85,8.22,cA,"A  Aims")
box(X0,6.88,R-X0,1.05,"#444","#f1f1f1",[
 "The Stuart–Rubin (2008) estimator when students are clustered in schools:",
 "1. bias: do school offsets ζ bias it, with constant or covariate-varying d?",
 "2. variance: do offsets add variance by deff_u, and do the model SE,",
 "    the C1-reuse SE and the clustered d model keep coverage at .95?",
 "3. school confounding: when ζ_k tracks b_k, the standardized school part of x,",
 "    what bias remains, and do the Mundlak term or within-school matching remove it?"],bold0=False)
arrow(3.3,6.85,6.68)
# D
cD="#2c5597"; band(4.12,6.68,cD,"D  Data-generating mechanism: two families of runs")
box(X0,5.18,3.05,1.22,cD,"#e8eef8",[
 "Main grid: 3,456 settings × 500",
 "54 Stuart–Rubin settings (σ²_T, a, δ₁,",
 "N_C1/N_T = 2 or 5; N_T = 100) ×",
 "64 cluster settings (n, J, ICC_x, τ²,",
 "R², matching within-school or pooled),",
 "ρ_xζ = 0; + 864 at ρ_xζ = .5",
 "on the same draws"])
box(X0,4.20,3.05,0.90,cD,"#e8eef8",[
 "Mechanism runs: 1,620 settings × 2,000",
 "N_T = 180–200; linear Y;",
 "within-school matching; τ² up to 1,",
 "ρ_xζ, ρ_φζ, curved gap dq·x², n = 6–30;",
 "+ 108 C1-reuse settings"])
bx=3.42; bw=R-bx
box(bx,5.75,bw,0.65,cD,"#e8eef8",["Schools k: school part b_k of x;", "offset ζ_k on Y, Var(ζ) = τ²;", "corr(b_k, ζ_k) = ρ_xζ"],bold0=False)
arrow(bx+1.5,5.75,5.62)
box(bx,4.88,bw,0.74,cD,"#e8eef8",["Covariate x and outcome Y","x = μ_g + σ_g(√ICC_x b_k + √(1 − ICC_x) z)","Y = f(x) + ζ_k + e; true effect 0","f(x) = exp(ax) for a ≠ 0, f(x) = x for a = 0"])
box(bx,4.20,bw,0.60,cD,"#ffffff",["Non-local C2 schools","J = 5 or unlimited","C2 − C1 gap d(x) = δ₀ + δ₁x (+ dq·x²)"],dash=True)
arrow(3.3,4.12,3.95)
# E
cE="#5b3a8c"; band(3.22,3.95,cE,"E  Estimands")
box(X0,3.25,R-X0,0.45,cE,"#f0ebf6",[
 "Primary: ATT, true value 0. Paired contrasts on the same draws: q(τ²) − q(0), q(dq) − q(0).",
 "Secondary: the D × x slope (true δ₁), for the slope error γ."],bold0=False)
arrow(3.3,3.22,3.05)
# M
cM="#2e7d32"; band(1.42,3.05,cM,"M  Methods: one estimator, four d models, three SEs")
box(X0,2.36,2.9,0.44,cM,"#e9f3ea",["Matching: within-school or pooled","greedy 1:1, caliper 0.2 SD"])
box(X0,1.45,2.9,0.78,cM,"#e9f3ea",["d model","constant; covariate-varying (D × x);","clustered; clustered with D × x;","Mundlak θM_g added to the two D × x models"])
mx=3.27
box(mx,1.45,R-mx,1.35,cM,"#e9f3ea",[
 "Stuart–Rubin (2008) adjustment",
 "1. Match T to C1; exact C2 twins for",
 "    the others and the matched C1.",
 "2. Estimate d from C1:C2; 50 draws;",
 "    Rubin's rules.",
 "SE: Rubin; C1-reuse; school bootstrap",
 "Comparator: local only"])
for yy in (2.58,1.84): ax.add_patch(FancyArrowPatch((X0+2.9,yy),(mx,yy),arrowstyle="-|>",mutation_scale=9,color="#333",lw=0.9))
arrow(3.3,1.42,1.25)
# P
cP="#a0522d"; band(0.05,1.25,cP,"P  Performance measures (each with its Monte Carlo SE)")
box(X0,0.08,2.9,0.92,cP,"#fbefe5",[
 "Per setting",
 "bias, split by σ²_T",
 "empirical and model SE; r_SE (RMS)",
 "coverage of the 95% interval",
 "φ, deff_T, deff_C2, deff_u; γ"])
box(mx,0.08,R-mx,0.92,cP,"#fbefe5",[
 "Against a prediction formula (same draws)",
 "A setting passes when its bias, variance",
 "or coverage is within 2 MCSE of the",
 "prediction. Reported: share of settings",
 "that pass; offset gap of the local pairs."])
fig.savefig("F0_simulation_flowchart.png",dpi=600)
