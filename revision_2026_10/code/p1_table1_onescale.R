## P1 Table 1 on one scale: sharedstat 0.2.0 two_direction() and kappa_from_blocks() on the Fay 15-min within-block
## log fold changes (diallelid fay_heat15, the array of P4), module bootstrap (125 GO-slim modules, 1000 draws).
## First check: forward/reverse equal P4 Table S11.8 point values to 1e-3, or stop.
library(sharedstat); stopifnot(packageVersion("sharedstat") == "0.2.0")
load("data/fay_heat15.rda"); X <- fay_heat15$X; mod <- fay_heat15$modules
P4 <- data.frame(t = c("Sc:Sk", "Sc:Sp", "Sc:Su", "Sk:Su", "Sp:Sk", "Sp:Su"), f = c(0.796, 0.740, 0.833, 0.756, 1.009, 0.941), r = c(0.886, 1.189, 0.974, 0.964, 0.778, 0.866))
out <- do.call(rbind, lapply(seq_len(nrow(P4)), function(i) { a <- strsplit(P4$t[i], ":")[[1]]
  ref <- paste0(a[1], ":", a[2]); rsp <- paste0(a[2], ":", a[1])
  r1 <- X[, ref, 1]; r2 <- X[, ref, 2]; y1 <- X[, rsp, 1]; y2 <- X[, rsp, 2]
  td <- two_direction(r1, r2, y1, y2, groups = mod, n_boot = 1000, seed = 20261030)
  k <- kappa_from_blocks(r1, r2, y1, y2, per = "block"); km <- kappa_from_blocks(r1, r2, y1, y2, per = "mean"); h <- reliability_from_blocks(r1, r2)$h
  e <- setNames(td$estimate, td$quantity); lo <- setNames(td$lower, td$quantity); hi <- setNames(td$upper, td$quantity)
  stopifnot(abs(e["forward"] - P4$f[i]) < 1e-3, abs(e["reverse"] - P4$r[i]) < 1e-3)
  data.frame(target = paste(a, collapse = " -> "), h_blockmean = h, kappa_block = k$kappa, kappa_mean = km$kappa, err_cor = k$cor_err,
             fwd = e["forward"], fwd_lo = lo["forward"], fwd_hi = hi["forward"], rev = e["reverse"], rev_lo = lo["reverse"], rev_hi = hi["reverse"],
             lambda = e["lambda"], lam_lo = lo["lambda"], lam_hi = hi["lambda"], rho = e["rho"], rho_lo = lo["rho"], rho_hi = hi["rho"], pattern = attr(td, "pattern")) }))
rownames(out) <- NULL; write.table(out, "out/p1_table1_onescale.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(cbind(out[1], round(out[2:16], 3), out[17]))
