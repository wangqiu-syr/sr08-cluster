# fig4.R: report Figure 5, Aim 3 (school confounding). Reads saved results only.
source("report/R/style.R")
rd <- function(f) read.csv(paste0(RES, f))
s1 <- rd("mechanism/offsets/results.csv"); s2 <- rd("mechanism/tau1_c2share/results.csv")
v5 <- rd("confounding/by_s2t_ratio.csv"); v5 <- v5[v5$table == "s2t", ]
pg <- read.csv(paste0(SR, "checks/pooled_gap.csv")); sp <- read.csv(paste0(OUTR, "pooled48_split.csv"))
r10 <- read.csv(paste0(OUTR, "row10_by_s2t.csv"))
## A: paired bias of the constant d, rho_xz = .5, ICC_x = .2, rho_phi_zeta = 0, tau2 = .1, .25 (N_T = 200) and 1; Eq. 9 from the replication files
sel <- function(d, st) { d <- d[d$rho == .5 & d$icc_x == .2 & d$r_pi == 0 & d$tau2 > 0, ]; d$stage <- st; d }
A <- rbind(sel(s1, "offsets"), sel(s2, "tau1_c2share")); stopifnot(nrow(A) == 108)
A$eq9 <- sapply(seq_len(nrow(A)), function(i) { r <- readRDS(sprintf("%smechanism/%s/reps/setting_%05d.rds", RES, A$stage[i], A$id[i]))$reps
  stopifnot(all(r$tau2 == A$tau2[i])); mean(r$covform, na.rm = TRUE) })
A$sd_eq9 <- NA
pa <- do.call(rbind, lapply(split(A, list(A$tau2, A$s2t)), function(d) data.frame(tau2 = d$tau2[1], s2t = d$s2t[1], k = nrow(d),
  bias = mean(d$bias_dq), mcse = xmc(item = "fig4a", tau2 = d$tau2[1], s2t = d$s2t[1]), eq9 = mean(d$eq9))))   # exact MCSE
pa <- pa[order(pa$s2t, pa$tau2), ]; print(pa, digits = 3)
## B: covariate-varying d, constant and clustered, with and without the Mundlak term, within-school matching, main grid at rho_xz = .5
est <- c("sr08_x", "sr08_xm", "clus_x", "clus_xm")
pb <- v5[v5$within & v5$est %in% est, c("est", "level", "settings", "bias", "mcse_bias", "slope_err")]
pb$mcse_bias <- mapply(function(e, s) xmc(item = "v5", est = e, stat = "bias", within = TRUE, s2t = s), pb$est, pb$level); print(pb, digits = 3)   # exact MCSE
## C: local-only bias, within-school against pooled; decomposition over 48 pooled settings (500 replications)
pc <- v5[v5$est == "local", c("within", "level", "bias", "mcse_bias")]
pc$mcse_bias <- mapply(function(w, s) xmc(item = "v5", est = "local", stat = "bias", within = w, s2t = s), pc$within, pc$level); print(pc, digits = 3)   # exact MCSE
dec <- c(bias = mean(pg$bias_local), gap = mean(pg$gap), xmis = mean(pg$bias_local - pg$gap), gap_b = mean(pg$gap_zb), approx = mean(pg$pred),
         mcse_bias = xmc(item = "pooled48"), mcse_gap = sp$mcse[2], mcse_xmis = sp$mcse[3], r_pred_gap = cor(pg$pred, pg$gap)); print(round(dec, 4))   # exact MCSE

draw <- function() {
  lay(matrix(c(1, 2, 3, 4, 5, 5), 3, byrow = TRUE), heights = c(1, 1, 0.36))   # 2 x 2 panels, three legend rows
  par(mar = c(3.1, 3.5, 1.9, 0.5), mgp = c(2.0, 0.45, 0), tcl = -0.25, las = 1, cex.axis = 0.9, cex.lab = 0.95)
  ## A
  tx <- sqrt(c(.1, .25, 1))
  plot(NA, xlim = c(0, 1.08), ylim = c(-0.078, 0.078), axes = FALSE, xlab = "\u03c4\u00b2  (spaced by \u03c4)",
       ylab = "paired bias  q(\u03c4\u00b2) \u2212 q(0)")
  abline(h = 0, col = "grey80"); box(col = "grey40"); ax(1, c(0, tx), c("0", ".1", ".25", "1")); tk <- seq(-.06, .06, .03); ax(2, tk, fp(tk, 2))
  for (s in c(.5, 1, 1.5)) { d <- pa[pa$s2t == s, ]; ps <- sh_s2t[as.character(s)]; x <- sqrt(d$tau2)
    lines(c(0, x), c(0, d$eq9), lty = 2, col = col_const)
    ebar(x, d$bias, d$mcse, col_const); points(x, d$bias, pch = ps, bg = col_const, col = col_const, cex = 1.0) }
  text(0.03, 0.06, expression(sigma[T]^2 * " = 1.5"), adj = c(0, 1), cex = 0.9); text(0.03, -0.06, expression(sigma[T]^2 * " = .5"), adj = c(0, 0), cex = 0.9)
  text(1.06, 0.007, expression(sigma[T]^2 * " = 1"), adj = c(1, 0), cex = 0.9)
  plab("A", "Offset term, constant d")
  ## B
  xb <- 1:3; off <- c(sr08_x = -0.21, sr08_xm = -0.07, clus_x = 0.07, clus_xm = 0.21)
  cl <- c(sr08_x = col_cov, sr08_xm = col_cov, clus_x = col_clusx, clus_xm = col_clusx)
  plot(NA, xlim = c(0.5, 3.5), ylim = c(-0.078, 0.078), axes = FALSE, xlab = expression(sigma[T]^2), ylab = "bias")   # widened for the exact MCSE bars
  abline(h = 0, col = "grey80"); box(col = "grey40"); ax(1, xb, c(".5", "1", "1.5")); tk <- seq(-.06, .06, .03); ax(2, tk, fp(tk, 2))
  ## Equation 9 bars drawn first and across the whole group, so every marker sits on top
  segments(xb - 0.32, r10$closed_form, xb + 0.32, r10$closed_form, lwd = 2)
  for (e in est) { d <- pb[pb$est == e, ]; x <- match(d$level, c(.5, 1, 1.5)) + off[e]
    ebar(x, d$bias, d$mcse_bias, cl[e]); points(x, d$bias, pch = 21, bg = if (grepl("xm", e)) "white" else cl[e], col = cl[e], cex = 1.0, lwd = 1.2) }
  plab("B", "Covariate-varying d, Mundlak")
  ## C
  plot(NA, xlim = c(0.5, 3.5), ylim = c(-0.118, 0.04), axes = FALSE, xlab = expression(sigma[T]^2), ylab = "local-only bias")
  abline(h = 0, col = "grey80"); box(col = "grey40"); ax(1, 1:3, c(".5", "1", "1.5")); tk <- seq(-.10, .04, .02); ax(2, tk, fp(tk, 2))
  for (w in c(TRUE, FALSE)) { d <- pc[pc$within == w, ]; x <- match(d$level, c(.5, 1, 1.5)) + if (w) -0.12 else 0.12
    ebar(x, d$bias, d$mcse_bias, "grey35"); points(x, d$bias, pch = if (w) 21 else 22, bg = col_loc, col = "grey35", cex = 1.0) }
  plab("C", "Within-school against pooled")
  ## D: pooled bias split over 48 pooled settings (Equation 11)
  plot(NA, xlim = c(0.4, 3.6), ylim = c(-0.118, 0.04), axes = FALSE, xlab = "", ylab = "local-only bias")
  abline(h = 0, col = "grey80"); box(col = "grey40"); ax(2, tk, fp(tk, 2))
  bx <- 1:3; bv <- dec[c("bias", "gap", "xmis")]
  rect(bx - 0.28, 0, bx + 0.28, bv, col = c(col_loc, "grey35", "grey85"), border = "grey30")
  stopifnot(abs(sp$value[1:3] - bv) < 1e-12, abs(sp$mcse[1] - dec[["mcse_bias"]]) < 1e-12); ebar(bx, bv, sp$mcse[1:3], "black")
  axis(1, at = bx, labels = FALSE); mtext(c("bias", "offset gap", "x mismatch"), side = 1, at = bx, line = 0.45, cex = 0.9)
  plab("D", "Pooled: bias split (Eq. 11)")
  ## legend
  par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 1), c(0, 1))
  ## three rows: the dashed Equation 9 lines and the sigma2_T shapes of A were not keyed before
  ## no blue square (drawn in no panel): constant d is keyed by the blue sigma2_T shapes of A
  leg_row(list(list(lg_pt2(col_cov), "covariate-varying d"), list(lg_pt2(col_clusx), "clustered + D \u00d7 x"),
               list(lg_none(), "(open: with the Mundlak term)"), list(lg_none(), "error bars: \u00b12 MCSE")), 0.84)
  leg_row(list(list(lg_none(), expression("constant d (A), " * sigma[T]^2 * ":")), list(lg_pt(25, col_const), ".5"), list(lg_pt(21, col_const), "1"), list(lg_pt(24, col_const), "1.5"),
               list(lg_seg(1, 2, col_const, len = 0.045), "Eq. 9 (A)"), list(lg_seg(2), "Eq. 9 (B)")), 0.5)
  leg_row(list(list(lg_pt(21, col_loc, "grey35"), "local only, within (C)"), list(lg_pt(22, col_loc, "grey35"), "local only, pooled (C)")), 0.16)}
save_fig("figure4_aim3_confounding", 5.4, draw)
for (i in seq_len(nrow(pa))) { tg <- paste0("_tau2", pa$tau2[i], "_s2t", pa$s2t[i]); keep("4A", paste0("bias", tg), pa$bias[i]); keep("4A", paste0("mcse", tg), pa$mcse[i]); keep("4A", paste0("eq9", tg), pa$eq9[i]); keep("4A", paste0("settings", tg), pa$k[i]) }
for (i in seq_len(nrow(pb))) { tg <- paste0("_", pb$est[i], "_s2t", pb$level[i]); keep("4B", paste0("bias", tg), pb$bias[i]); keep("4B", paste0("mcse", tg), pb$mcse_bias[i]) }
for (i in 1:3) keep("4B", paste0("eq9_s2t", r10$s2t[i]), r10$closed_form[i])
for (i in seq_len(nrow(pc))) { tg <- paste0("_", ifelse(pc$within[i], "within", "pooled"), "_s2t", pc$level[i]); keep("4C", paste0("bias", tg), pc$bias[i]); keep("4C", paste0("mcse", tg), pc$mcse_bias[i]) }
for (k in names(dec)) keep("4D", paste0("pooled48_", k), dec[[k]])
write.csv(do.call(rbind, numbers), paste0(OUTR, "figure4_numbers.csv"), row.names = FALSE)
