# fig1.R: the anatomy figure (report Figure 2) (schematics only, no data).
# Group colours appear only as small symbols; the true d line
# is black dashed; method colours as in Figures 2-4 (constant d blue, covariate-varying d vermilion, Mundlak open).
# no glyphs the PDF font lacks (proportional sign, subscript digits,
# combining macron); panel C's dashed path ends in its own arrowhead; panel D's two arrows end on their lines.
source("report/R/style.R")
H <- 6.75
sw <- function(s, cex = 0.9, font = 1) strwidth(s, units = "user", cex = cex, font = font)
wrap <- function(txt, width, cex) { w <- strsplit(txt, " ", fixed = TRUE)[[1]]; out <- character(); cur <- ""
  for (x in w) { cand <- if (nzchar(cur)) paste(cur, x) else x
    if (sw(cand, cex) > width && nzchar(cur)) { out <- c(out, cur); cur <- x } else cur <- cand }
  c(out, cur) }
wtext <- function(x, y, txt, width, cex = 0.9, lh = 0.145, col = "black", font = 1) {
  for (l in wrap(txt, width, cex)) { text(x, y, l, adj = c(0, 1), cex = cex, col = col, font = font); y <- y + lh }; invisible(y) }
## real subscripts and superscripts in the text lines: "_" after a letter starts a subscript (letters, digits,
## Greek), "\u00b2" is a superscript, stacked over a following subscript; each line is drawn as one plotmath expression
subch <- function(c) grepl("^[A-Za-z0-9]$", c) || (utf8ToInt(c) >= 0x370 && utf8ToInt(c) <= 0x3ff)
rword <- function(w, font = 1) {
  ch <- strsplit(w, "")[[1]]; n <- length(ch); out <- NULL; base <- ""; i <- 1
  add <- function(e) out <<- if (is.null(out)) e else call("*", out, e)
  flush <- function() { if (nzchar(base)) add(base); base <<- "" }
  while (i <= n) {
    if ((ch[i] == "\u00b2" || (ch[i] == "_" && i < n)) && nzchar(base)) {
      b <- substring(base, nchar(base)); base <- substring(base, 1, nchar(base) - 1); flush()
      sup <- NULL; sb <- NULL
      if (ch[i] == "\u00b2") { sup <- "2"; i <- i + 1 }
      if (i < n && ch[i] == "_") { j <- i + 1; while (j <= n && subch(ch[j])) j <- j + 1
        if (j > i + 1) { sb <- paste(ch[(i + 1):(j - 1)], collapse = ""); i <- j } }
      e <- b; if (!is.null(sb)) e <- call("[", e, sb); if (!is.null(sup)) e <- call("^", e, sup); add(e)
    } else { base <- paste0(base, ch[i]); i <- i + 1 }
  }
  flush(); if (is.null(out)) out <- ""; if (font == 2) call("bold", out) else out }
PH <- quote(vphantom("\u221a[Ag"["k"]^"2"))     # same height and depth on every line
rline <- function(words, font = 1) { e <- PH
  for (k in seq_along(words)) e <- call("*", e, if (k > 1) call("*", " ", rword(words[k], font)) else rword(words[k], font)); as.expression(e) }
rwrap <- function(txt, width, cex) { w <- strsplit(txt, " ", fixed = TRUE)[[1]]; out <- list(); cur <- character()
  for (x in w) { cand <- c(cur, x)
    if (length(cur) && strwidth(rline(cand), units = "user", cex = cex) > width) { out[[length(out) + 1]] <- cur; cur <- x } else cur <- cand }
  c(out, list(cur)) }
rtext <- function(x, y, txt, width = Inf, cex = 0.9, lh = 0.145, col = "black", font = 1) {
  for (l in rwrap(txt, width, cex)) { text(x, y, rline(l, font), adj = c(0, 1), cex = cex, col = col); y <- y + lh }; invisible(y) }
## circumflex drawn on a "d" whose left edge is at xl, in a line drawn with adj = c(0, 0.5) at y (plotmath
## hat() sits above and left of the d); sizes in em of the 0.9 text
dhat <- function(xl, y, cex = 0.9, lwd = 0.8) { em <- strwidth("M", units = "user", cex = cex) / 0.833
  xc <- xl + 0.5 * strwidth("d", units = "user", cex = cex) + DHX * em; yb <- y - DHY * em
  segments(c(xc - 0.17 * em, xc), c(yb, yb - 0.17 * em), c(xc, xc + 0.17 * em), c(yb - 0.17 * em, yb), lwd = lwd, lend = 1) }
DHX <- 0; DHY <- 0.68
rrect <- function(x0, y0, x1, y1, r = 0.05, col = NA, border = "grey40", lwd = 1, lty = 1) {
  arc <- function(cx, cy, a) { th <- seq(a, a + pi / 2, length.out = 8); cbind(cx + r * cos(th), cy - r * sin(th)) }
  polygon(rbind(arc(x1 - r, y0 + r, 0), arc(x0 + r, y0 + r, pi / 2), arc(x0 + r, y1 - r, pi), arc(x1 - r, y1 - r, 3 * pi / 2)), col = col, border = border, lwd = lwd, lty = lty) }
arr <- function(x0, y0, x1, y1, col = "grey15", lty = 1, lwd = 1.1) arrows(x0, y0, x1, y1, length = 0.06, angle = 22, col = col, lty = lty, lwd = lwd)
ptitle <- function(x, y, lab, txt) { text(x, y, lab, adj = c(0, 1), font = 2, cex = 1.05); text(x + 0.2, y, txt, adj = c(0, 1), font = 2, cex = 1.0) }
fT <- "#F3F6FA"; fC2 <- "#FFF8EC"

draw <- function() {
  par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), xpd = NA)
  plot.new(); plot.window(c(0, W), c(H, 0), xaxs = "i", yaxs = "i")
  text(3.4, H - 0.1, "Schematic, illustrative values", adj = c(0, 0.5), font = 3, cex = 0.9, col = "grey40")
  segments(3.25, 0.25, 3.25, H - 0.1, col = "grey85"); segments(0.05, 3.42, W - 0.05, 3.42, col = "grey85")

  ## ---------------- A: schools, offsets and the three legs
  ptitle(0.05, 0.06, "A", "Schools, offsets and the three legs")
  bx <- c(0.25, 0.9, 1.55); bw <- 0.58; y0 <- 0.62; y1 <- 1.62
  for (k in 1:3) { rrect(bx[k], y0, bx[k] + bw, y1, col = fT)
    text(bx[k] + bw / 2, y0 - 0.06, bquote(zeta[.(k)] * ", " * b[.(k)]), adj = c(0.5, 0), cex = 0.9)
    points(bx[k] + seq(0.1, 0.48, length.out = 4), rep(y0 + 0.28, 4), pch = 16, col = gT, cex = 0.9)
    points(bx[k] + seq(0.08, 0.5, length.out = 5), rep(y0 + 0.78, 5), pch = 15, col = gC1, cex = 0.8) }
  text(0.08, y0 + 0.28, "T", cex = 0.9, col = gT, font = 2); text(0.08, y0 + 0.78, "C1", cex = 0.9, col = gC1, font = 2)
  ## C2 schools
  cx0 <- 2.6; cx1 <- 3.15; text((cx0 + cx1) / 2, y0 - 0.06, expression(bold("C2") * ": " * zeta[j]), adj = c(0.5, 0), cex = 0.9, col = gC2)   # group colour, like T and C1
  text(bx[2] + bw / 2, y0 - 0.25, "treated schools k", adj = c(0.5, 0), cex = 0.9, col = "grey30"); text(cx1, y0 - 0.25, "J non-local schools", adj = c(1, 0), cex = 0.9, col = "grey30")
  for (j in 1:3) { yy <- y0 + (j - 1) * 0.345; rrect(cx0, yy, cx1, yy + 0.3, col = fC2, border = "#C9A25E", r = 0.04)
    points(cx0 + seq(0.12, 0.48, length.out = 4), rep(yy + 0.15, 4), pch = 17, col = gC2, cex = 0.85) }
  ## legs
  arr(bx[1] + 0.25, y0 + 0.34, bx[1] + 0.21, y0 + 0.71); text(bx[1] + 0.27, y0 + 0.53, "leg 1", adj = c(0, 0.5), cex = 0.9)
  arr(bx[3] + 0.49, y0 + 0.27, cx0 + 0.08, y0 + 0.15); text(2.37, y0 + 0.36, "leg 2", adj = c(0.5, 0), cex = 0.9)
  arr(bx[3] + 0.51, y0 + 0.78, cx0 + 0.08, y0 + 0.84); text(2.37, y0 + 0.88, "leg 3", adj = c(0.5, 1), cex = 0.9)
  yA <- 1.86
  yA <- rtext(0.05, yA, "x = \u03bc_g + \u03c3_g(\u221aICC_x b_k + \u221a(1 \u2212 ICC_x) z), with b_k the standardized school part of x. The outcome adds the school offset \u03b6_k (variance \u03c4\u00b2); \u03c1_x\u03b6 = corr(b_k, \u03b6_k).", 3.1) + 0.05
  yA <- wtext(0.05, yA, "Leg 1: a treated student and its C1 match, in its own school (within-school) or any school (pooled).", 3.1) + 0.05
  yA <- wtext(0.05, yA, "Leg 2: a treated student with no local match (share \u03c6) and its exact C2 twin, adjusted by the estimate of d.", 3.1) + 0.05
  yA <- wtext(0.05, yA, "Leg 3: matched C1 students and their C2 twins, the d sample, on which d is estimated.", 3.1)

  ## ---------------- B: where the offsets go
  xB <- 3.4; ptitle(xB, 0.06, "B", "Where the offsets go")
  lb <- c("Leg 1", "Leg 2", "Leg 3"); lt <- c("\u03b6_k \u2212 \u03b6_k = 0 within school: the offset cancels", "treated school's \u03b6_k against a C2 school's \u03b6_j", "C1 school's \u03b6_k against its twin's \u03b6_j, in the d sample")
  for (i in 1:3) { yy <- 0.42 + (i - 1) * 0.19; rtext(xB, yy, lb[i], font = 2); rtext(xB + 0.48, yy, lt[i]) }
  ## four treated schools with phi_k
  phis <- c(.2, .4, .6, .8); sx <- xB + c(0.05, 0.8, 1.55, 2.3); sy <- 1.05
  for (k in 1:4) { rrect(sx[k], sy, sx[k] + 0.68, sy + 0.32, col = fT, r = 0.04)
    nk <- round(5 * phis[k]); cols <- c(rep(NA, 5 - nk), rep(gC2, nk))
    for (i in 1:5) points(sx[k] + 0.1 + (i - 1) * 0.12, sy + 0.16, pch = 21, bg = if (is.na(cols[i])) gT else gC2, col = gT, cex = 1.0, lwd = 1.3)
    text(sx[k] + 0.34, sy + 0.37, bquote(phi[k] == .(fp(phis[k], 1))), adj = c(0.5, 1), cex = 0.9)
    text(sx[k] + 0.34, sy + 0.55, bquote(alpha[k] - beta[k] ~ .(if (k <= 2) "< 0" else "> 0")), adj = c(0.5, 1), cex = 0.9, col = "grey25") }
  points(xB + 0.06, 1.95, pch = 16, col = gT, cex = 1.0); text(xB + 0.12, 1.95, "matched in own school", adj = c(0, 0.5), cex = 0.9)
  points(xB + 1.6, 1.95, pch = 21, bg = gC2, col = gT, cex = 1.0, lwd = 1.3); text(xB + 1.66, 1.95, "matched in C2 (leg 2)", adj = c(0, 0.5), cex = 0.9)
  yB <- 2.12
  yB <- rtext(xB, yB, "Offset error (Eq.\u00a02) = \u03c6 \u03a3_k (\u03b1_k \u2212 \u03b2_k) \u03b6_k \u2212 \u03c6 \u03a3_j (\u03b1_j \u2212 \u03b2_j) \u03b6_j, where \u03b1 and \u03b2 are a school's shares of the T:C2 units and of the C1:C2 pairs. Within schools, \u03b1_k \u2212 \u03b2_k is proportional to \u03c6_k \u2212 \u03c6.", 3.0) + 0.06
  yB <- rtext(xB, yB, "Its variance (Eqs.\u00a04\u20136): V_true = deff_u \u00b7 V_counted, with deff_u = (deff_T + deff_C2)/2, E[deff_C2] = 1 \u2212 1/J and deff_T = 1 + (n \u2212 1) roh_\u03c6. Rubin's rules count V_counted, as if the offsets were student noise.", 3.0)

  ## ---------------- C: within-school against pooled matching
  yC <- 3.52; ptitle(0.05, yC, "C", "Within-school against pooled matching")
  b1 <- c(0.3, 3.95, 1.45, 5.0); b2 <- c(1.9, 3.95, 3.05, 5.0)
  rrect(b1[1], b1[2], b1[3], b1[4], col = fT); rrect(b2[1], b2[2], b2[3], b2[4], col = "#FBF1F4")
  text((b1[1] + b1[3]) / 2, b1[2] - 0.05, expression("low " * b[k] * ", low " * zeta[k]), adj = c(0.5, 0), cex = 0.9)
  text((b2[1] + b2[3]) / 2, b2[2] - 0.05, expression("high " * b[k] * ", high " * zeta[k]), adj = c(0.5, 0), cex = 0.9)
  arr(0.2, 4.95, 0.2, 4.05, col = "grey40"); text(0.1, 4.5, "x", adj = c(0.5, 0.5), cex = 0.9, col = "grey30")
  points(1.15, 4.2, pch = 16, col = gT, cex = 1.2); text(1.08, 4.2, "treated, high x", adj = c(1, 0.5), cex = 0.9)
  points(0.62, 4.72, pch = 15, col = gC1, cex = 1.1); arr(1.1, 4.27, 0.68, 4.66); text(0.78, 4.43, "within", adj = c(1, 0.5), cex = 0.9)
  points(2.25, 4.2, pch = 15, col = gC1, cex = 1.1)
  text(0.62, 4.86, "C1 match", adj = c(0.5, 0.5), cex = 0.9, col = gC1); text(2.25, 4.36, "C1 match", adj = c(0.5, 0.5), cex = 0.9, col = gC1)   # label the squares
  ## the dashed path runs into its own arrowhead: the head sits on the path's last point, along its tangent
  xs <- seq(1.21, 2.19, length.out = 40); ys <- 4.2 - 0.32 * sin(pi * (xs - 1.21) / (2.19 - 1.21)); ne <- length(xs)
  lines(xs, ys, lty = 2, col = "grey15", lwd = 1.1); arr(xs[ne - 1], ys[ne - 1], xs[ne], ys[ne], lty = 1)
  text(1.7, 4.14, "pooled", adj = c(0.5, 0.5), cex = 0.9)
  yc <- 5.14
  yc <- rtext(0.05, yc, "With \u03c1_x\u03b6 > 0, pooled matching takes the C1 match from a pseudoschool of C1 students from all schools. A C1 student with the same x tends to come from a school with larger b_k, and so larger \u03b6_k: an offset gap in the local pairs that no d model removes (Eq.\u00a011). Within-school matching makes this gap 0.", 3.1) + 0.06
  yc <- rtext(0.05, yc, "The offsets still enter through the weights: \u03c6_k rises with b_k when \u03c3\u00b2_T > 1 and falls when \u03c3\u00b2_T < 1, so the bias E[(1/K)\u00a0\u03a3_k\u00a0(\u03c6_k\u00a0\u2212\u00a0\u03c6)\u00a0\u03b6_k]/(1\u00a0\u2212\u00a0\u03c6) has the sign of \u03c1_x\u03b6(\u03c3\u00b2_T\u00a0\u2212\u00a01) (Eq.\u00a09).", 3.1)

  ## ---------------- D: the d models
  xD <- 3.4; ptitle(xD, yC, "D", "The d models")
  par(fig = c(3.62 / W, 6.42 / W, 1 - 5.55 / H, 1 - 3.72 / H), mar = c(1.6, 1.6, 0.2, 0.2), new = TRUE, xpd = FALSE, mgp = c(0.5, 0.2, 0))
  plot(NA, xlim = c(-1.5, 2.5), ylim = c(-0.9, 3.25), axes = FALSE, xlab = "", ylab = "")
  rect(-1.5, -2, 0.3, 4, col = "grey94", border = NA); rect(0.9, -2, 2.5, 4, col = "grey94", border = NA); box(col = "grey40")
  title(xlab = "x", line = 0.4, cex.lab = 0.9); title(ylab = "d(x) = C2 \u2212 C1", line = 0.4, cex.lab = 0.9)
  d0 <- 0.3; d1 <- 0.8; dx <- function(x) d0 + d1 * x; xa <- -0.6; xb <- 1.7; g <- -0.45
  abline(d0, d1, lty = 2, lwd = 1.6)
  xm <- seq(-1.5, 2.5, length.out = 9); lines(xm, dx(xm), col = col_cov, lwd = 1.0); points(xm[c(2, 4, 6, 8)], dx(xm[c(2, 4, 6, 8)]), pch = 21, bg = "white", col = col_cov, cex = 1.0, lwd = 1.2)
  abline(h = dx(xa), col = col_const, lwd = 1.6)
  abline(dx(xa) - (d1 + g) * xa, d1 + g, col = col_cov, lwd = 1.6)
  segments(xa, -2, xa, 2.45, col = "grey55", lty = 3); segments(xb, -2, xb, 2.45, col = "grey55", lty = 3)   # stop below the labels
  arrows(xa, -0.62, xb, -0.62, code = 3, length = 0.05, angle = 22, col = "grey20"); text((xa + xb) / 2, -0.55, expression(Delta * x), adj = c(0.5, 0), cex = 0.9)
  ## each two-headed arrow ends on the two lines at its own x, so it crosses neither
  xr <- xb + 0.12; xg <- xb - 0.12; cv <- function(x) dx(xa) + (d1 + g) * (x - xa)
  arrows(xr, dx(xa), xr, dx(xr), code = 3, length = 0.04, angle = 22, col = col_const); text(xr + 0.05, dx(xb) - 0.42, expression(delta[1] * Delta * x), adj = c(0, 0.5), cex = 0.9, col = col_const)
  arrows(xg, cv(xg), xg, dx(xg), code = 3, length = 0.04, angle = 22, col = col_cov); text(xg - 0.05, (dx(xg) + cv(xg)) / 2, expression(gamma * Delta * x), adj = c(1, 0.5), cex = 0.9, col = col_cov)
  text(-1.45, 3.15, "C1:C2 pairs:\nd is estimated here", adj = c(0, 1), cex = 0.9, col = "grey25"); text(0.95, 3.15, "T:C2 units:\nd is applied here", adj = c(0, 1), cex = 0.9, col = "grey25")
  par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), new = TRUE, xpd = NA); plot.window(c(0, W), c(H, 0), xaxs = "i", yaxs = "i")
  ly <- 5.72; lx <- xD
  segments(lx, ly, lx + 0.25, ly, lty = 2, lwd = 1.6); text(lx + 0.32, ly, expression("true d(x) = " * delta[0] + delta[1] * x), adj = c(0, 0.5), cex = 0.9)   # plotmath subscripts: the PDF font lacks the subscript digits
  segments(lx, ly + 0.19, lx + 0.25, ly + 0.19, col = col_const, lwd = 1.6); text(lx + 0.32, ly + 0.19, expression(paste("constant d: bias \u2248 \u2212", phi, delta[1], Delta, "x (Eq. 3)")), adj = c(0, 0.5), cex = 0.9); dhat(lx + 0.32 + sw("constant "), ly + 0.19)
  segments(lx, ly + 0.38, lx + 0.25, ly + 0.38, col = col_cov, lwd = 1.6); text(lx + 0.32, ly + 0.38, expression("covariate-varying d under school confounding:"), adj = c(0, 0.5), cex = 0.9); dhat(lx + 0.32 + sw("covariate-varying "), ly + 0.38)
  text(lx + 0.32, ly + 0.54, "slope error \u03b3, adds \u03c6\u03b3\u0394x (Eq. 10)", adj = c(0, 0.5), cex = 0.9)
  segments(lx, ly + 0.73, lx + 0.25, ly + 0.73, col = col_cov, lwd = 1.0); points(lx + 0.125, ly + 0.73, pch = 21, bg = "white", col = col_cov, lwd = 1.2)
  text(lx + 0.32, ly + 0.73, expression("with the Mundlak term " * theta * M[g] * ": " * gamma * " \u2248 0"), adj = c(0, 0.5), cex = 0.9)
}
save_fig("figure1_anatomy", H, draw)
