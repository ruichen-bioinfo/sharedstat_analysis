## P2 Figure 5: drug-specific readouts and the external Msn2/4 class.
suppressPackageStartupMessages(library(data.table))
src <- readLines("code/p2_ncr.R"); eval(parse(text = src[1:grep("^score <- function", src)]))
op <- function() par(ps = 8, cex = 1, mgp = c(2, 0.6, 0), tcl = -0.3, las = 1)
lab <- function(x) mtext(x, side = 3, adj = -0.14, font = 2, line = 0.3, xpd = NA)
N <- fread("out/p2_ncr_class_scores.tsv"); CV <- fread("out/p2_condvar.tsv"); X <- fread("out/p2_external_msn.tsv")
CO <- c("25_0", "37_10", "37_30", "42_10", "42_30"); cl <- c("25 °C", "37 °C 10 min", "37 °C 30 min", "42 °C 10 min", "42 °C 30 min")
gcol <- c(Wildtype = "#404040", HSF1.KD = "#D55E00", MSN24.KO = "#56B4E9", Double.KDKO = "#00366C")
cairo_pdf("figures/p2/P2_Figure5.pdf", 6.85, 3.2, pointsize = 8); par(mfrow = c(1, 3)); op(); par(mar = c(5.2, 3.6, 1.7, 0.6))
## (a) RP library score per genotype and condition
D <- data.table(SM[, .(knockout, cond)], z = score(E, SETS$RP, ref))
plot(NA, xlim = c(0.6, 5.4), ylim = c(-2.3, 3.4), xaxt = "n", xlab = "", ylab = "RP score (log2, vs reference)"); axis(1, 1:5, cl, las = 2, cex.axis = 0.95)
for (k in names(gcol)) { x <- D[knockout == k][, .(m = mean(z)), by = cond][match(CO, cond)]; off <- (match(k, names(gcol)) - 2.5) * 0.12
  points(1:5 + off, D[knockout == k][match(CO, cond)]$z * NA, pch = NA); lines(1:5 + off, x$m, col = gcol[k], lwd = 1.2)
  pts <- D[knockout == k]; points(match(pts$cond, CO) + off, pts$z, col = gcol[k], pch = 19, cex = 0.55) }
legend("bottomleft", c("wild type", "Hsf1-depleted", "msn2Δ msn4Δ", "double"), col = gcol, lwd = 1.2, pch = 19, bty = "n"); mtext("ribosomal-protein genes", side = 3, line = 0.2); lab("a")
## (b) drug-plus-depletion contrast r with pooled and condition-specific intervals
sets <- c(RP = "RP", NCR_all = "Gln3/Gat1, all", NCR_noheat = "Gln3/Gat1, not heat-induced")
plot(NA, xlim = c(0.6, 5.4), ylim = c(-1, 0.8), xaxt = "n", xlab = "", ylab = "drug-plus-depletion contrast r"); axis(1, 1:5, cl, las = 2, cex.axis = 0.95); abline(h = 0, lty = 2)
sc <- c(RP = "#000000", NCR_all = "#009E73", NCR_noheat = "#E69F00")
for (i in seq_along(sets)) { s <- names(sets)[i]; x <- CV[set == s][match(CO, cond)]; xx <- 1:5 + (i - 2) * 0.17
  arrows(xx, x$lo_pooled, xx, x$hi_pooled, angle = 90, code = 3, length = 0.02, col = sc[s]); arrows(xx + 0.05, x$lo_cond, xx + 0.05, x$hi_cond, angle = 90, code = 3, length = 0.02, col = adjustcolor(sc[s], 0.45))
  points(xx, x$r, pch = 19, col = sc[s], cex = 0.8) }
text(3, 0.75, "RP at 37 °C 30 min: -3.59 (off scale)", cex = 0.95)
legend("bottomleft", sets, col = sc, pch = 19, bty = "n"); mtext("drug readouts", side = 3, line = 0.2); lab("b")
## (c) external Msn2/4 class interaction
Y <- X[set %in% c("ext_all", "ext_not_in_P2_Msn", "P2_Msn24_only") & estimand %in% c("I(25)", "I(37/10)", "I(37/30)", "I(42/30)")]
ee <- c("I(25)", "I(37/10)", "I(37/30)", "I(42/30)"); el <- c("25 °C", "37 °C 10 min", "37 °C 30 min", "42 °C 30 min")
xc <- c(ext_all = "#CC79A7", ext_not_in_P2_Msn = "#56B4E9", P2_Msn24_only = "#404040"); xl <- c(ext_all = "external class (111)", ext_not_in_P2_Msn = "external, outside ours (96)", P2_Msn24_only = "in-sample Msn2/4-only (267)")
plot(NA, xlim = c(0.6, 4.4), ylim = c(-3, 1.4), xaxt = "n", xlab = "", ylab = "class interaction I vs reference"); axis(1, 1:4, el, las = 2, cex.axis = 0.95); abline(h = 0, lty = 2)
for (i in seq_along(xc)) { s <- names(xc)[i]; x <- Y[set == s][match(ee, estimand)]; xx <- 1:4 + (i - 2) * 0.17
  arrows(xx, x$lo, xx, x$hi, angle = 90, code = 3, length = 0.02, col = xc[s]); points(xx, x$est, pch = 19, col = xc[s], cex = 0.8) }
legend("bottomleft", xl, col = xc, pch = 19, bty = "n"); mtext("Msn2/4 class defined in Solís et al. data", side = 3, line = 0.2, adj = 0.8); lab("c")
dev.off(); cat("ok\n")
