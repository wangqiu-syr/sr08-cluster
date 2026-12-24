## Counted-variance check: what does Rubin's T_Rubin count for the school offsets?
## Design: rubin_terms_model.md, Section 9. Reads saved replication files only (results/mechanism/offsets,
## tau1_c2share and school_size: reps/ and meta.rds); no new simulation.
## Usage, from the repository root: Rscript math/counted_variance_check.R results/mechanism math/results
args <- commandArgs(TRUE); root <- args[1]; out <- args[2]
rd <- function(st, id) readRDS(file.path(root, st, "reps", sprintf("setting_%05d.rds", id)))$reps

## One paired setting: tau2 > 0 (i1) against its tau2 = 0 baseline (i0), which shares every draw.
one_pair <- function(st, g, i0, i1, m) {
  R0 <- rd(st, i0); R1 <- rd(st, i1); s <- g[i1, ]
  stopifnot(identical(R0$rep, R1$rep), isTRUE(all.equal(R0$pi_c2, R1$pi_c2)))   # same matches
  Nt <- s$Nt; n <- s$n; K <- Nt / n; J <- s$M; t2 <- s$tau2
  phi <- R1$pi_c2; n2 <- R1$n_c2; n1 <- R1$n_pairs
  stopifnot(isTRUE(all.equal(n2, phi * Nt)))
  Vphi <- R1$var_pi_k
  SAk <- (1 + Vphi / phi^2) / K; SBk <- (1 + Vphi / (1 - phi)^2) / K          # treated-school shares
  if (is.finite(J)) { SAj <- 1 / J + (1 - 1 / J) / n2; SBj <- 1 / J + (1 - 1 / J) / n1 }   # expected
  else { SAj <- 1 / n2; SBj <- 1 / n1 }                                        # J unlimited: exact
  ds2 <- t2 * n1 * ((1 - SBk) + (1 - SBj)) / (2 * n1 - 3)                      # predicted change in s^2
  infl <- (2 * n1 - 3) / (2 * n1 - 5)                                          # E(1/chi^2) factor
  PU  <- t2 * (n2 * ((1 - SAk) + (1 - SAj)) + (n1 * n2 / Nt) * (R1$S_T + R1$S_C2)) / (Nt * (Nt - 1))
  PU2 <- (n1 * n2 / Nt) * (2 / n1) * infl * ds2 / (Nt * (Nt - 1))             # wider d draws, between legs
  PB  <- (1 + 1 / m) * phi^2 * (2 / n1) * infl * ds2
  d <- data.frame(rep = R1$rep, phi = phi, Delta = R1$se_sr08^2 - R0$se_sr08^2, P = PU + PU2 + PB,
                  Vc = R1$V_counted, Vt = R1$V_true, deffu = (R1$D + R1$D2) / 2,
                  ds2_obs = if (!is.null(R1$s2hat_d)) R1$s2hat_d - R0$s2hat_d else NA_real_, ds2 = ds2)
  ok <- stats::complete.cases(d[, c("Delta", "P", "Vc", "Vt")]); d[!ok, -1] <- NA
  d
}

S <- list(); V <- list(); runs <- c("offsets", "tau1_c2share", "school_size")
for (st in runs) {
  meta <- readRDS(file.path(root, st, "meta.rds")); g <- meta$grid; m <- meta$J
  rpi <- if (!is.null(g$r_pi)) g$r_pi else rep(0, nrow(g))
  key <- if (!is.null(g$pair)) g$pair else g$cell
  win <- if (!is.null(g$within)) g$within else rep(TRUE, nrow(g))
  ids1 <- which(g$tau2 > 0 & g$rho == 0 & rpi == 0 & win)
  for (i1 in ids1) {
    i0 <- which(key == key[i1] & g$tau2 == 0 & g$rho == 0 & rpi == 0); stopifnot(length(i0) == 1)
    d <- one_pair(st, g, i0, i1, m); s <- g[i1, ]
    dl <- d$Delta - d$P; dv <- d$Delta - d$Vc; R <- sum(!is.na(dl))
    S[[length(S) + 1]] <- data.frame(run = st, id = i1, Nt = s$Nt, n = s$n, K = s$Nt / s$n, J = s$M,
      tau2 = s$tau2, s2t = s$s2t, icc_x = s$icc_x, ratio = s$ratio, R = R,
      phi = mean(d$phi, na.rm = TRUE),
      R_obs = mean(d$Delta, na.rm = TRUE) / mean(d$Vc, na.rm = TRUE),
      R_C1 = mean(d$P, na.rm = TRUE) / mean(d$Vc, na.rm = TRUE),
      z_C1 = mean(dl, na.rm = TRUE) / (sd(dl, na.rm = TRUE) / sqrt(R)),
      z_bench = mean(dv, na.rm = TRUE) / (sd(dv, na.rm = TRUE) / sqrt(R)),
      deff_u = mean(d$deffu, na.rm = TRUE),
      ratio_obs = mean(d$Vt, na.rm = TRUE) / mean(d$Delta, na.rm = TRUE),
      ratio_C2 = mean(d$Vt, na.rm = TRUE) / mean(d$P, na.rm = TRUE),
      s2_obs_pred = mean(d$ds2_obs, na.rm = TRUE) / mean(d$ds2, na.rm = TRUE),
      z_s2 = { e <- d$ds2_obs - d$ds2; if (all(is.na(e))) NA_real_ else mean(e, na.rm = TRUE) / (sd(e, na.rm = TRUE) / sqrt(sum(!is.na(e)))) })
    V[[length(V) + 1]] <- d
  }
}
S <- do.call(rbind, S)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
write.csv(S, file.path(out, "counted_variance_settings.csv"), row.names = FALSE)

## Cells: run x J x n x tau2. Settings in a cell share the replication draws, so the cell MCSE uses
## the per-replication mean over its settings (counts shared draws once).
S$cell <- paste(S$run, S$J, S$n, S$tau2, sep = "|")
C <- do.call(rbind, lapply(split(seq_len(nrow(S)), S$cell), function(ix) {
  M <- function(v) rowMeans(sapply(V[ix], `[[`, v), na.rm = TRUE)
  D <- M("Delta"); P <- M("P"); Vc <- M("Vc"); Vt <- M("Vt"); R <- sum(!is.na(D - P))
  mc <- function(e) sd(e, na.rm = TRUE) / sqrt(R)
  data.frame(run = S$run[ix[1]], Nt = S$Nt[ix[1]], n = S$n[ix[1]], K = S$K[ix[1]], J = S$J[ix[1]],
    tau2 = S$tau2[ix[1]], settings = length(ix),
    R_obs = mean(D) / mean(Vc), mcse_R = mc(D) / mean(Vc), R_C1 = mean(P) / mean(Vc),
    z_C1 = mean(D - P) / mc(D - P), z_bench = mean(D - Vc) / mc(D - Vc),
    deff_u = mean(S$deff_u[ix]), ratio_obs = mean(Vt) / mean(D), ratio_C2 = mean(Vt) / mean(P),
    s2_obs_pred = mean(S$s2_obs_pred[ix]),
    share_C1_2mcse = mean(abs(S$z_C1[ix]) <= 2), share_bench_2mcse = mean(abs(S$z_bench[ix]) <= 2))
}))
C <- C[order(match(C$run, runs), -C$J, C$n, C$tau2), ]; rownames(C) <- NULL
write.csv(C, file.path(out, "counted_variance_cells.csv"), row.names = FALSE)

r3 <- function(x) { x[] <- lapply(x, function(v) if (is.numeric(v)) round(v, 3) else v); x }
options(width = 200)
cat("Settings:", nrow(S), "\n\n"); print(r3(C), row.names = FALSE)
cat("\nBy J (all settings):\n")
print(r3(do.call(rbind, lapply(split(S, S$J), function(x) data.frame(J = x$J[1], settings = nrow(x),
  R_obs = mean(x$R_obs), R_C1 = mean(x$R_C1), share_C1_2mcse = mean(abs(x$z_C1) <= 2),
  share_bench_2mcse = mean(abs(x$z_bench) <= 2), C1_within_2pct = mean(abs(x$R_obs / x$R_C1 - 1) <= .02),
  deff_u = mean(x$deff_u), ratio_obs = mean(x$ratio_obs), ratio_C2 = mean(x$ratio_C2),
  s2_obs_pred = mean(x$s2_obs_pred, na.rm = TRUE), share_s2_2mcse = mean(abs(x$z_s2) <= 2, na.rm = TRUE))))), row.names = FALSE)
