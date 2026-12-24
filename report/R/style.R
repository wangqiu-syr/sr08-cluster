# style.R: shared style for the report figures.
# 6.5 in wide, 300 dpi PNG plus PDF (both Cairo, Arial), pointsize 9; smallest text cex 0.9 = 8.1 pt.
SR  <- ""                                    # run every script from the repository root
RES <- "results/"
FIG <- paste0(SR, "report/figures/"); OUTR <- paste0(SR, "report/results/")
W <- 6.5
## one colour per method; Mundlak versions use open markers
col_const <- "#0072B2"; col_cov <- "#D55E00"; col_clus <- "#009E73"; col_clusx <- "#56B4E9"
col_c1 <- "#CC79A7"; col_loc <- "#999999"
## groups, Figure 1 only
gT <- "#0072B2"; gC1 <- "#009E73"; gC2 <- "#E69F00"
sh_s2t <- c("0.5" = 25, "1" = 21, "1.5" = 24)          # sigma2_T: down triangle, circle, up triangle
al <- function(col, a) adjustcolor(col, alpha.f = a)
mn <- "\u2212"
fz <- function(x, d = 3) gsub("-", mn, formatC(x, format = "f", digits = d))               # -0.083 -> −0.083
fp <- function(x, d = 3) sub("^(\u2212?)0\\.", "\\1.", fz(x, d))                            # .955, −.083
## draw the same figure to PNG and PDF: f is a function of no arguments that draws it
## both devices are Cairo; plotmath Greek and math signs come from Arial, as the text (no Symbol font)
SYMF <- cairoSymbolFont("Arial", usePUA = FALSE)
save_fig <- function(name, H, f) {
  png(paste0(FIG, name, ".png"), width = W, height = H, units = "in", res = 300, pointsize = 9, bg = "white", type = "cairo", family = "Arial", symbolfamily = SYMF)
  f(); dev.off()
  cairo_pdf(paste0(FIG, name, ".pdf"), width = W, height = H, pointsize = 9, family = "Arial", symbolfamily = SYMF)
  f(); dev.off()
  message("wrote ", name, ".png/.pdf (", W, " x ", H, " in)")
}
## a panel letter at the top left of the current plot region
plab <- function(lab, txt = NULL) {
  u <- par("usr"); x <- grconvertX(0.005, "ndc"); 
  mtext(lab, side = 3, line = 0.35, adj = 0, at = u[1] - 0.16 * diff(u[1:2]), font = 2, cex = 1.05)
  if (!is.null(txt)) mtext(txt, side = 3, line = 0.35, adj = 0, at = u[1], cex = 0.95)
}
ebar <- function(x, y, m, col, lwd = 0.9) segments(x, y - 2 * m, x, y + 2 * m, col = col, lwd = lwd)
## zero is written "0" on every axis
ax <- function(side, at, labels = at, ...) { if (!is.logical(labels)) { labels <- gsub("-", mn, labels); labels[abs(at) < 1e-9] <- "0" }
  axis(side, at = at, labels = labels, cex.axis = 0.9, ...) }
## layout() shrinks cex to .66 with 3+ columns; reset it so that cex values are true multiples of 9 pt
lay <- function(...) { layout(...); par(cex = 1) }
## legend rows: each item is list(symbol-drawing function, label); spacing from the label widths
lg_pt  <- function(pch, bg, col = bg, cex = 1, lwd = 1) function(x, y) { points(x + 0.008, y, pch = pch, bg = bg, col = col, cex = cex, lwd = lwd); 0.016 }
lg_pt2 <- function(col, pch = 21) function(x, y) { points(x + 0.008, y, pch = pch, bg = col, col = col); points(x + 0.026, y, pch = pch, bg = "white", col = col, lwd = 1.2); 0.034 }
lg_seg <- function(lwd = 2, lty = 1, col = "black", len = 0.028) function(x, y) { segments(x, y, x + len, y, lwd = lwd, lty = lty, col = col); len }
## dashed lines in two method colours, stacked (closed forms drawn in each method's colour)
lg_dash2 <- function(cols, len = 0.045, dy = 0.09) function(x, y) { segments(x, y + dy, x + len, y + dy, lty = 2, col = cols[1]); segments(x, y - dy, x + len, y - dy, lty = 2, col = cols[2]); len }
lg_none <- function() function(x, y) -0.006
leg_row <- function(items, y, x0 = 0.005, gap = 0.028, cex = 0.9) {
  x <- x0
  for (it in items) { w <- it[[1]](x, y); text(x + w + 0.006, y, it[[2]], adj = c(0, 0.5), cex = cex)
    x <- x + w + 0.006 + strwidth(it[[2]], cex = cex) + gap }
  if (x > 1.0) message("legend row too wide: ", round(x, 3))
}
## exact MCSE of a cell mean, from report/results/exact_mcse.csv (written by exact_mcse.R)
xmc <- function(...) { if (!exists("XM_")) XM_ <<- read.csv(paste0(OUTR, "exact_mcse.csv")); a <- list(...); d <- XM_
  for (k in names(a)) d <- d[!is.na(d[[k]]) & d[[k]] == a[[k]], ]; if (nrow(d) != 1) stop("xmc: ", nrow(d), " rows for ", paste(names(a), a, collapse = ", ")); d$mcse_exact }
numbers <- list()
keep <- function(fig, what, value) numbers[[length(numbers) + 1]] <<- data.frame(figure = fig, what = what, value = value)