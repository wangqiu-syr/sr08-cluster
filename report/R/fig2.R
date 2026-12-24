# fig2.R: report Figure 3, Aim 1 (bias with school offsets). Reads saved results only.
source("report/R/style.R")
v4 <- read.csv(paste0(RES, "main_grid/summary.csv"))
s3 <- read.csv(paste0(RES, "mechanism/curved_gap/results.csv"))
## A: paired bias q(.25) - q(0), main grid, delta1 = 0, pairs that differ only in tau2 (shared draws)
key <- c("d1", "ratio", "s2t", "a", "n", "M", "icc_x", "within", "r2")
z0 <- v4[v4$d1 == 0 & v4$tau2 == 0, ]; z1 <- v4[v4$d1 == 0 & v4$tau2 == .25, ]
P <- merge(z0, z1, by = key, suffixes = c("0", "1")); stopifnot(nrow(P) == 576)
pa <- do.call(rbind, lapply(c(.5, 1, 1.5), function(s) { p <- P[P$s2t == s, ]
  data.frame(s2t = s, pairs = nrow(p),
    const = mean(p$bias_sr081 - p$bias_sr080), m_const = xmc(item = "offset_pair", est = "sr08", s2t = s),     # exact MCSE
    clus = mean(p$bias_clus1 - p$bias_clus0), m_clus = xmc(item = "offset_pair", est = "clus", s2t = s)) }))
## B: observed against predicted bias -phi delta1 Delta x, main grid, delta1 = .5 and 1
B <- v4[v4$d1 > 0, ]; stopifnot(nrow(B) == 2304)
pb <- data.frame(d1 = c(.5, 1), obs_const = tapply(B$bias_sr08, B$d1, mean), pred = tapply(B$mean_pred_bias, B$d1, mean),
  r_const = c(cor(B$bias_sr08[B$d1 == .5], B$mean_pred_bias[B$d1 == .5]), cor(B$bias_sr08[B$d1 == 1], B$mean_pred_bias[B$d1 == 1])),
  max_abs_cov = tapply(abs(B$bias_sr08x), B$d1, max))
## C: paired bias q(dq) - q(0) with a curved gap, mechanism runs, tau2 = 0 (tau2 = .25 differs by <= .002)
C3 <- s3[s3$tau2 == 0, ]
pc <- aggregate(cbind(pbias_sr08, pbias_sr08x, pred_sr08, pred_sr08x) ~ dq + s2t, C3, mean)
pc$m_const <- mapply(function(d, s) xmc(item = "dq", est = "sr08", dq = d, s2t = s), pc$dq, pc$s2t)    # exact MCSE
pc$m_cov <- mapply(function(d, s) xmc(item = "dq", est = "sr08x", dq = d, s2t = s), pc$dq, pc$s2t)
pc$settings <- aggregate(pbias_sr08 ~ dq + s2t, C3, length)$pbias_sr08
print(pa, digits = 3); print(pb, digits = 3); print(pc, digits = 3)
d2 <- merge(s3[s3$tau2 == 0, ], s3[s3$tau2 == .25, ], by = c("dq", "s2t", "icc_x", "ratio", "n", "M"))
cat("max |tau2 .25 - tau2 0| paired bias: const", max(abs(d2$pbias_sr08.y - d2$pbias_sr08.x)), " cov", max(abs(d2$pbias_sr08x.y - d2$pbias_sr08x.x)), "\n")
cat("C3 rows", nrow(C3), "\n")
B0 <- merge(B, v4[v4$d1 == 0, ], by = setdiff(key, "d1"), suffixes = c("", ".0")); B0 <- B0[B0$tau2 == B0$tau2.0, ]
cat("cov d: max |bias|", max(abs(B$bias_sr08x)), " max |bias(d1) - bias(0)|", max(abs(B0$bias_sr08x - B0$bias_sr08x.0)), " rows", nrow(B0), "\n")

draw <- function() {
  lay(matrix(c(1, 2, 3, 4, 4, 4), 2, byrow = TRUE), widths = c(1, 1.15, 1.15), heights = c(1, 0.2))
  par(mar = c(3.1, 3.6, 1.9, 0.5), mgp = c(2.0, 0.45, 0), tcl = -0.25, las = 1, cex.axis = 0.9, cex.lab = 0.95)
  ## A
  plot(NA, xlim = c(0.5, 3.5), ylim = c(-0.0065, 0.0065), axes = FALSE, xlab = expression(sigma[T]^2), ylab = "")
  title(ylab = "paired bias  q(\u03c4\u00b2 = .25) \u2212 q(0)", line = 2.55)
  abline(h = 0, col = "grey50"); box(col = "grey40")
  ax(1, 1:3, c(".5", "1", "1.5")); ax(2, seq(-0.006, 0.006, 0.003), c("-.006", "-.003", "0", ".003", ".006"))
  for (i in 1:3) { s <- c(.5, 1, 1.5)[i]
    ebar(i - 0.12, pa$const[i], pa$m_const[i], col_const); points(i - 0.12, pa$const[i], pch = sh_s2t[as.character(s)], bg = col_const, col = col_const, cex = 1.0)
    ebar(i + 0.12, pa$clus[i], pa$m_clus[i], col_clus); points(i + 0.12, pa$clus[i], pch = sh_s2t[as.character(s)], bg = col_clus, col = col_clus, cex = 1.0) }
  plab("A", "Offsets unrelated to x")
  ## B
  lim <- c(min(c(B$mean_pred_bias, B$bias_sr08, B$bias_clus)), 0.13)
  plot(NA, xlim = lim, ylim = lim, axes = FALSE, xlab = expression("predicted  " - phi * delta[1] * Delta * x), ylab = "observed bias")
  abline(0, 1, col = "grey50"); abline(h = 0, col = "grey80"); box(col = "grey40")
  tk <- seq(-0.8, 0, 0.2); ax(1, tk, fp(tk, 1)); ax(2, tk, fp(tk, 1))
  ## the clustered d lies on the constant d: draw it as green crosses, under the blue dots
  for (k in list(list("bias_sr08x", "mcse_bias_sr08x", col_cov), list("bias_clus", "mcse_bias_clus", col_clus), list("bias_sr08", "mcse_bias_sr08", col_const)))
    ebar(B$mean_pred_bias, B[[k[[1]]]], B[[k[[2]]]], al(k[[3]], 0.18), lwd = 0.5)
  points(B$mean_pred_bias, B$bias_sr08x, pch = 16, cex = 0.28, col = al(col_cov, 0.6))
  points(B$mean_pred_bias, B$bias_clus, pch = 4, cex = 0.5, lwd = 0.7, col = al(col_clus, 0.85))
  points(B$mean_pred_bias, B$bias_sr08, pch = 16, cex = 0.24, col = al(col_const, 0.75))
  text(-0.47, -0.66, "observed = predicted", adj = c(0, 0.5), cex = 0.9, col = "grey30")
  plab("B", expression(paste("Extrapolation, ", delta[1], " = .5 and 1")))
  ## C
  yl <- range(c(pc$pbias_sr08, pc$pbias_sr08x, pc$pred_sr08, pc$pred_sr08x, 0)) + c(-0.03, 0.03)
  plot(NA, xlim = c(-0.02, 0.29), ylim = yl, axes = FALSE, xlab = "dq", ylab = expression("paired bias  " * q(dq) - q(0)))
  abline(h = 0, col = "grey80"); box(col = "grey40"); ax(1, c(0, .1, .25), c("0", ".1", ".25")); tk <- seq(-0.4, 0, 0.1); ax(2, tk, fp(tk, 1))
  off <- c("0.5" = -0.009, "1" = 0, "1.5" = 0.009)
  for (s in c(.5, 1, 1.5)) { d <- pc[pc$s2t == s, ]; o <- off[as.character(s)]; ps <- sh_s2t[as.character(s)]
    lines(c(0, d$dq) + o, c(0, d$pred_sr08), col = col_const, lty = 2); lines(c(0, d$dq) + o, c(0, d$pred_sr08x), col = col_cov, lty = 2)
    ebar(d$dq + o, d$pbias_sr08, d$m_const, col_const); points(d$dq + o, d$pbias_sr08, pch = ps, bg = col_const, col = col_const, cex = 0.95)
    ebar(d$dq + o, d$pbias_sr08x, d$m_cov, col_cov); points(d$dq + o, d$pbias_sr08x, pch = ps, bg = col_cov, col = col_cov, cex = 0.95) }
  plab("C", "Curved gap")
  ## legend row
  par(mar = c(0, 0, 0, 0)); plot.new(); plot.window(c(0, 1), c(0, 1))
  ## colour keys are circles (a mark drawn in every panel), not squares (drawn in none)
  ## keys name their panels: C has no clustered d, A has no covariate-varying d
  leg_row(list(list(lg_pt(21, col_const), "constant d"), list(lg_pt(21, col_cov), "covariate-varying d (B, C)"), list(lg_pt(21, col_clus), "clustered d (A, B)"),
               list(lg_dash2(c(col_const, col_cov)), "prediction formula (C)")), 0.75)   # glyph matches the coloured dashed lines "closed form" -> "prediction formula", as in the draft
  leg_row(list(list(lg_none(), expression(sigma[T]^2 * " (A, C):")), list(lg_pt(25, "grey40"), ".5"), list(lg_pt(21, "grey40"), "1"), list(lg_pt(24, "grey40"), "1.5"),
               list(lg_pt(16, "grey40", cex = 0.5), "one setting (B)"), list(lg_pt(4, col_clus, cex = 0.8, lwd = 0.9), "clustered d (B)"), list(lg_none(), "bars: \u00b12 MCSE")), 0.25)
}
save_fig("figure2_aim1_bias", 3.4, draw)
for (i in 1:3) { keep("2A", paste0("const_paired_s2t", pa$s2t[i]), pa$const[i]); keep("2A", paste0("const_mcse_s2t", pa$s2t[i]), pa$m_const[i])
  keep("2A", paste0("clus_paired_s2t", pa$s2t[i]), pa$clus[i]); keep("2A", paste0("clus_mcse_s2t", pa$s2t[i]), pa$m_clus[i]) }
for (i in 1:2) { keep("2B", paste0("obs_const_d1_", pb$d1[i]), pb$obs_const[i]); keep("2B", paste0("pred_d1_", pb$d1[i]), pb$pred[i]); keep("2B", paste0("cor_const_d1_", pb$d1[i]), pb$r_const[i]); keep("2B", paste0("max_abs_cov_d1_", pb$d1[i]), pb$max_abs_cov[i]) }
for (i in seq_len(nrow(pc))) for (v in c("pbias_sr08", "m_const", "pred_sr08", "pbias_sr08x", "m_cov", "pred_sr08x")) keep("2C", paste0(v, "_dq", pc$dq[i], "_s2t", pc$s2t[i]), pc[[v]][i])
write.csv(do.call(rbind, numbers), paste0(OUTR, "figure2_numbers.csv"), row.names = FALSE)
