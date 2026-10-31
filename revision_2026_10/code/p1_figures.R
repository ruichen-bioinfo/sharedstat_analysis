suppressPackageStartupMessages(library(data.table))
op <- function() par(ps = 8, cex = 1, mgp = c(2, 0.6, 0), tcl = -0.3, las = 1)
lab <- function(x) mtext(x, side = 3, adj = -0.12, font = 2, line = 0.3, xpd = NA)
## Figure 1: (A) expected naive gain vs h at gamma 1.1 with the yeast median; (B) workflow
cairo_pdf("figures/p1/P1_Figure1.pdf", 6.85, 2.9, pointsize = 8); layout(matrix(1:2, 1), widths = c(1, 1.35)); op(); par(mar = c(3.4, 3.6, 1.6, 0.6))
h <- seq(0.8, 1, 0.001); plot(h, 1.1 * h, type = "l", lwd = 1.6, ylim = c(0.85, 1.12), xlab = "reference-arm reliability, h", ylab = "expected naive gain (true γ = 1.1)")
abline(h = 1, lty = 2); abline(v = 1 / 1.1, lty = 3); points(0.894, 1.1 * 0.894, pch = 19); text(0.894, 1.1 * 0.894, "median h = 0.89", pos = 2)
text(1 / 1.1, 1.11, "threshold 1/1.1 = 0.91", pos = 2); text(0.84, 1.005, "no divergence", pos = 3); lab("A")
par(mar = c(0.5, 0.5, 1.6, 0.5)); plot(NA, xlim = c(-0.6, 10.6), ylim = c(0.8, 10), axes = FALSE, xlab = "", ylab = "")
bx <- function(x, y, w, hh, t, col = "grey92") { rect(x - w / 2, y - hh / 2, x + w / 2, y + hh / 2, col = col, border = "grey30"); text(x, y, t) }
bx(2.2, 8.6, 5.2, 1.9, "replicate blocks\nreliability_from_blocks()  ->  h\nkappa_from_blocks()  ->  κ")
bx(2.2, 5.8, 5.2, 1.9, "diagnose\nnaive_gain_bias(h, γ, κ)\nadmission_checklist()")
bx(8, 8.6, 5, 1.9, "two_direction()\ngain both ways, λ, ρ, pattern\n(module bootstrap)", "#DCEBF7")
bx(8, 5.8, 5, 1.9, "read the pattern\nρ < 1 | λ ≠ 1 | ordering", "#DCEBF7")
bx(2.2, 2.4, 5.2, 1.9, "no valid instrument:\nreport sensitivity to h, γ, κ", "grey97")
bx(8, 2.4, 5.4, 1.9, "instrument with argued exclusion:\niv_gain() with strength flag\n(conditional estimate)", "grey97")
arrows(2.2, 7.65, 2.2, 6.75, length = 0.06); arrows(4.8, 8.6, 5.5, 8.6, length = 0.06); arrows(8, 7.65, 8, 6.75, length = 0.06)
arrows(2.2, 4.85, 2.2, 3.35, length = 0.06); arrows(3.6, 4.85, 6.8, 3.35, length = 0.06); lab("B"); dev.off()
## Figure 5: two-direction readout per hybrid
T <- fread("out/p1_table1_onescale.tsv")
nm <- c("Sc -> Sk" = "S. cer × S. kud", "Sc -> Sp" = "S. cer × S. par", "Sc -> Su" = "S. cer × S. uva", "Sk -> Su" = "S. kud × S. uva", "Sp -> Sk" = "S. par × S. kud", "Sp -> Su" = "S. par × S. uva")
cairo_pdf("figures/p1/P1_Figure5.pdf", 6.85, 2.8, pointsize = 8); par(mfrow = c(1, 3)); op(); par(mar = c(3.4, 7.6, 1.6, 0.6))
y <- 6:1; pan <- list(list("gain in both orders", c("fwd", "fwd_lo", "fwd_hi"), c("rev", "rev_lo", "rev_hi"), c(0.6, 1.62)),
                      list("amplitude ratio λ", c("lambda", "lam_lo", "lam_hi"), NULL, c(0.7, 1.25)), list("correlation ρ", c("rho", "rho_lo", "rho_hi"), NULL, c(0.75, 1.02)))
for (k in seq_along(pan)) { p <- pan[[k]]; plot(NA, xlim = p[[4]], ylim = c(0.5, 7.6), yaxt = "n", xlab = p[[1]], ylab = "")
  axis(2, y, nm[T$target], las = 1, font = 3); abline(v = 1, lty = 2)
  a <- p[[2]]; segments(T[[a[2]]], y + if (is.null(p[[3]])) 0 else 0.12, T[[a[3]]], y + if (is.null(p[[3]])) 0 else 0.12, lwd = 1.4); points(T[[a[1]]], y + if (is.null(p[[3]])) 0 else 0.12, pch = 19)
  if (!is.null(p[[3]])) { b <- p[[3]]; segments(T[[b[2]]], y - 0.12, T[[b[3]]], y - 0.12, lwd = 1.4, col = "#D55E00"); points(T[[b[1]]], y - 0.12, pch = 17, col = "#D55E00")
    legend("topright", c("ref.: allele 1", "ref.: allele 2"), pch = c(19, 17), col = c("black", "#D55E00"), bty = "n") }
  lab(LETTERS[k]) }
dev.off(); cat("ok\n")
