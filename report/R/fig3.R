# fig3.R: report Figure 4, Aim 2 (standard errors and coverage). Reads saved results only.
source("report/R/style.R")
rd <- function(f) read.csv(paste0(RES, f))
s1 <- rd("mechanism/offsets/results.csv"); s2 <- rd("mechanism/tau1_c2share/results.csv"); s4 <- rd("mechanism/school_size/results.csv")
v4 <- rd("main_grid/summary.csv"); rse <- rd("main_grid/rse_by_setting.csv")
c1 <- rd("c1_reuse/summary.csv"); ci <- rd("c1_reuse_inexact/summary.csv")
nul <- function(d) d[d$rho == 0 & d$r_pi == 0 & d$tau2 > 0, ]
## A: observed against a priori predicted coverage, mechanism runs, rho_xz = 0, rho_phi_zeta = 0, tau2 > 0
A <- rbind(cbind(nul(s1), fam = "N_T = 200"), cbind(nul(s2), fam = "N_T = 200"), cbind(nul(s4), fam = "N_T = 180"))
A$z <- (A$cover_sr08 - A$cover_pred_sr08) / A$mcse_cover; stopifnot(nrow(A) == 600)
cat("A: pass", mean(abs(A$z) <= 2), " cover range", range(A$cover_sr08), "\n")
cat("A: tau2 = 1, n 10/20: pass", mean(abs(A$z[A$tau2 == 1 & A$n %in% c(10, 20)]) <= 2), " misses above", all(A$z[A$tau2 == 1 & A$n %in% c(10, 20) & abs(A$z) > 2] > 0), "\n")
## B: coverage against r_SE, main grid, delta1 = 0
B <- merge(v4[v4$d1 == 0, ], rse[, c("id", "rse_sr08", "rse_clus")], by = "id"); stopifnot(nrow(B) == 1152)
pr <- function(r) 2 * pnorm(1.96 * r) - 1
cat("B: const mean rSE", mean(B$rse_sr08), " cover", mean(B$cover_sr08), " pred", mean(pr(B$rse_sr08)), "\n")
mid <- B$rse_clus >= .8 & B$rse_clus <= 1.2; hi <- B$rse_clus > 1.2
cat("B: clus 0.8-1.2: n", sum(mid), " cover", mean(B$cover_clus[mid]), " pred", mean(pr(B$rse_clus[mid])), "| > 1.2: n", sum(hi), " cover", mean(B$cover_clus[hi]), " pred", mean(pr(B$rse_clus[hi])), "\n")
cat("B: tau2 .25: const", mean(B$cover_sr08[B$tau2 == .25]), " clus", mean(B$cover_clus[B$tau2 == .25]), "| tau2 0: const", mean(B$cover_sr08[B$tau2 == 0]), " clus", mean(B$cover_clus[B$tau2 == 0]), "\n")
## C: Rubin's rules and SE_c by tau2, exact and inexact twins
g <- list(list(c1$cover_a, c1$cover_c), list(ci$cover_a[ci$jit == .2], ci$cover_c[ci$jit == .2]), list(ci$cover_a[ci$jit == .5], ci$cover_c[ci$jit == .5]),
          list(nul(s4)$cover_sr08[nul(s4)$tau2 == .25], nul(s4)$cover_c[nul(s4)$tau2 == .25]), list(nul(s4)$cover_sr08[nul(s4)$tau2 == 1], nul(s4)$cover_c[nul(s4)$tau2 == 1]))
glab <- c("0", "0, jit .2", "0, jit .5", ".25", "1"); gm <- t(sapply(g, function(x) sapply(x, mean))); gn <- sapply(g, function(x) length(x[[1]]))
## exact MCSE of a group mean of coverage (settings share draws), from exact_mcse.csv
gmc <- t(sapply(glab, function(gl) c(xmc(item = "fig3c", est = "rubin", group = gl), xmc(item = "fig3c", est = "se_c", group = gl))))
print(cbind(group = glab, settings = gn, rubin = round(gm[, 1], 4), se_c = round(gm[, 2], 4), mc_r = signif(gmc[, 1], 2), mc_c = signif(gmc[, 2], 2)), quote = FALSE)

draw <- function() {
  lay(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), widths = c(1, 1, 1.25), heights = c(1, 0.2))
  par(mar = c(3.1, 3.4, 1.9, 0.5), mgp = c(2.0, 0.45, 0), tcl = -0.25, las = 1, cex.axis = 0.9, cex.lab = 0.95)
  ## A
  ## axes start at .90, a round value just below every point; no per-point bars
  ## (they hid the points): a grey band gives +-2 x the median MCSE around the line; open shapes so overlapping tau2 groups stay visible
  lim <- c(0.90, 0.96); sh <- c("0.1" = 22, "0.25" = 21, "1" = 23)
  stopifnot(min(A$cover_pred_sr08, A$cover_sr08) > lim[1], max(A$cover_pred_sr08, A$cover_sr08) < lim[2])
  plot(NA, xlim = lim, ylim = lim, xaxs = "i", yaxs = "i", axes = FALSE, xlab = "predicted coverage", ylab = "observed coverage")
  bw <- 2 * median(A$mcse_cover); polygon(c(lim, rev(lim)), c(lim - bw, rev(lim) + bw), col = "grey90", border = NA)
  abline(0, 1, col = "grey50"); abline(h = .95, v = .95, col = "grey80", lty = 3); box(col = "grey40")
  tk <- seq(.90, .96, .02); ax(1, tk, fp(tk, 2)); ax(2, tk, fp(tk, 2))
  points(A$cover_pred_sr08, A$cover_sr08, pch = sh[as.character(A$tau2)], bg = NA, col = al(col_const, 0.75), cex = 0.5, lwd = 0.6)
  legend("bottomright", c(".1", ".25", "1"), title = "\u03c4\u00b2", pch = sh, pt.bg = NA, col = col_const, bty = "n", cex = 0.9, pt.cex = 0.9, y.intersp = 0.9)
  plab("A", "A priori prediction, constant d")
  ## B
  ## y-axis starts at .84, a round value below every point; no per-point bars
  ## (MCSE about .01 per setting at R = 500, in the Note); clustered d as green crosses, constant d as blue dots on top
  stopifnot(min(B$cover_sr08, B$cover_clus) > .84, max(B$cover_sr08, B$cover_clus) <= 1)
  plot(NA, xlim = c(0.75, 1.55), ylim = c(0.84, 1.0), yaxs = "i", axes = FALSE, xlab = expression(r[SE]), ylab = "coverage")
  box(col = "grey40"); ax(1, seq(.8, 1.5, .1), FALSE); ax(1, seq(.8, 1.4, .2), c(".8", "1", "1.2", "1.4")); tk <- seq(.84, 1, .04); ax(2, tk, fp(tk, 2))
  abline(h = .95, col = "grey85", lty = 3)
  points(B$rse_clus, B$cover_clus, pch = 4, cex = 0.45, lwd = 0.6, col = al(col_clus, 0.6))
  points(B$rse_sr08, B$cover_sr08, pch = 16, cex = 0.3, col = al(col_const, 0.6))
  xx <- seq(.75, 1.55, .01); lines(xx, pr(xx), lwd = 1.3)
  plab("B", expression(paste("Coverage against ", r[SE], ", ", delta[1], " = 0")))
  ## C
  plot(NA, xlim = c(0.5, 5.5), ylim = c(0.895, 0.98), axes = FALSE, xlab = "", ylab = "coverage")
  rect(0.3, .95 - 2 * sqrt(.95 * .05 / 2000), 5.7, .95 + 2 * sqrt(.95 * .05 / 2000), col = "grey92", border = NA)
  abline(h = .95, col = "grey50"); box(col = "grey40"); tk <- seq(.90, .98, .02); ax(2, tk, fp(tk, 2))
  axis(1, at = 1:5, labels = FALSE); mtext(c("0", "0", "0", ".25", "1"), side = 1, at = 1:5, line = 0.4, cex = 0.9)
  mtext(c("exact", "jit .2", "jit .5", "exact", "exact"), side = 1, at = 1:5, line = 1.2, cex = 0.9, col = "grey30")
  mtext("\u03c4\u00b2", side = 1, at = 0.42, adj = 1, line = 0.4, cex = 0.9); mtext("twins", side = 1, at = 0.42, adj = 1, line = 1.2, cex = 0.9, col = "grey30")   # row labels
  abline(v = 3.5, col = "grey70", lty = 3)
  for (i in 1:5) { for (j in 1:2) { cl <- c(col_const, col_c1)[j]; xj <- i + c(-0.13, 0.13)[j]
    pts <- g[[i]][[j]]; points(xj + runif(length(pts), -0.06, 0.06), pts, pch = 16, cex = 0.25, col = al(cl, 0.35))
    ebar(xj, gm[i, j], gmc[i, j], "black"); points(xj, gm[i, j], pch = 22, bg = cl, col = "black", cex = 1.05) } }
  text(2, 0.978, "no offsets", cex = 0.9, col = "grey30"); text(4.5, 0.978, "offsets", cex = 0.9, col = "grey30")
  plab("C", "Rubin's rules and the C1-reuse SE")
  par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 1), c(0, 1))
  ## legend now also keys the dots and squares of C, and says which panel each item belongs to
  ## every key is a mark drawn in a panel: dots, crosses, black-edged squares (C)
  leg_row(list(list(lg_pt(16, col_const, cex = 0.6), "constant d, Rubin's rules"), list(lg_pt(4, col_clus, cex = 0.8, lwd = 0.9), "clustered d (B)"),
               list(lg_pt(16, col_c1, cex = 0.6), "C1-reuse SE (C)")), 0.75)
  leg_row(list(list(lg_pt(22, "grey88", "grey88", cex = 1.3), "\u00b12 MCSE of one setting (A, C)"), list(lg_seg(1.3), expression("2\u03a6(1.96 " * r[SE] * ") \u2212 1 (B)")),
               list(lg_pt(22, "grey70", "black"), "group mean, \u00b12 MCSE bars (C)")), 0.25)
}
set.seed(1); save_fig("figure3_aim2_coverage", 3.4, draw)
keep("3A", "pass_share", mean(abs(A$z) <= 2)); keep("3A", "settings", nrow(A)); keep("3A", "cover_min", min(A$cover_sr08)); keep("3A", "cover_max", max(A$cover_sr08))
keep("3B", "const_mean_rse", mean(B$rse_sr08)); keep("3B", "const_cover", mean(B$cover_sr08)); keep("3B", "const_pred", mean(pr(B$rse_sr08)))
keep("3B", "clus_mid_cover", mean(B$cover_clus[mid])); keep("3B", "clus_mid_pred", mean(pr(B$rse_clus[mid]))); keep("3B", "clus_hi_n", sum(hi)); keep("3B", "clus_hi_cover", mean(B$cover_clus[hi])); keep("3B", "clus_hi_pred", mean(pr(B$rse_clus[hi])))
for (i in 1:5) { keep("3C", paste0("rubin_", glab[i]), gm[i, 1]); keep("3C", paste0("se_c_", glab[i]), gm[i, 2]); keep("3C", paste0("mcse_rubin_", glab[i]), gmc[i, 1]); keep("3C", paste0("mcse_se_c_", glab[i]), gmc[i, 2]); keep("3C", paste0("settings_", glab[i]), gn[i]) }
write.csv(do.call(rbind, numbers), paste0(OUTR, "figure3_numbers.csv"), row.names = FALSE)
