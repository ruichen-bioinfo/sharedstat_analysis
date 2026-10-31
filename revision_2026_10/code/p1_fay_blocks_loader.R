## Loader for the Fay et al. heat blocks (copied from the review check script; inputs in ../data/03_external/fay2023 (manifests/EXTERNAL_INPUTS.tsv)).
## Exploratory check for the P3 review (not a registered analysis).
## Question: how much of the parental remainder T = P - C lies along the shared heat program,
## and does the fall of the cis share survive removal of that axis?
## Data: Fay et al. 2023 OSF 7kunf htseq.ortho.csv + design.csv (same files and gene filter as P4 fay_heat15).
suppressPackageStartupMessages({ library(data.table); library(edgeR) })
D <- "../data/03_external/fay2023"
sh <- fread(file.path(D, "design.csv")); sh[, Time := as.integer(as.character(Time))]
sh[, s := as.character(Allele)][, parent := !grepl("x", Strain)]
sh[, t := ifelse(parent, s, mapply(function(st, a) setdiff(strsplit(st, "x")[[1]], a), Strain, s))]
sh[, cell := paste0(s, ":", t)]
key <- paste(sh$Strain, sh$Allele, sh$Condition, sh$Time, sep = ".")
sh[, Block := ave(seq_along(key), key, FUN = seq_along)]
dat <- fread(file.path(D, "htseq.ortho.csv"), fill = TRUE)[one == 1 & all4 == 1]
cnt <- as.matrix(dat[, sh$Name, with = FALSE]); cnt[is.na(cnt)] <- 0
rownames(cnt) <- make.unique(dat$Name)
hs <- sh[Condition == "heat"]
cellmean <- sapply(split(hs$Name, hs$cell), function(nm) rowMeans(cnt[, nm, drop = FALSE]))
U <- rownames(cnt)[apply(cellmean >= 10, 1, all) & apply(cnt[, hs$Name] > 0, 1, all)]
cat("genes", length(U), "\n")
SP <- c("Sc", "Sk", "Sp", "Su"); TT <- c(15, 30, 60)
## log normalised expression per block (TMM within block over U)
L <- list()
for (b in 1:2) {
  sb <- hs[Block == b]; y <- DGEList(cnt[U, sb$Name]); y <- calcNormFactors(y, method = "TMM")
  lc <- log(t(t(y$counts) / (y$samples$lib.size * y$samples$norm.factors)))
  L[[b]] <- list(lc = lc, sb = sb)
}
resp <- function(cl, tm, b) { sb <- L[[b]]$sb; lc <- L[[b]]$lc
  n1 <- sb[cell == cl & Time == tm, Name]; n0 <- sb[cell == cl & Time == 0, Name]; stopifnot(length(n1) == 1, length(n0) == 1)
  lc[, n1] - lc[, n0] }
R <- array(NA, c(length(U), 16, 3, 2), dimnames = list(U, NULL, TT, 1:2)); cells <- character(16); k <- 0
for (a in SP) for (bb in SP) { k <- k + 1; cells[k] <- paste0(a, ":", bb)
  for (it in seq_along(TT)) for (b in 1:2) R[, k, it, b] <- resp(cells[k], TT[it], b) }
dimnames(R)[[2]] <- cells
crosses <- combn(SP, 2)
amp2 <- function(x1, x2) mean(((x1 + x2) / 2)^2) - mean(((x2 - x1) / 2)^2)   # noise-corrected mean square
out <- list()
for (j in 1:ncol(crosses)) { A <- crosses[1, j]; B <- crosses[2, j]
  for (it in seq_along(TT)) {
    P <- sapply(1:2, function(b) R[, paste0(A, ":", A), it, b] - R[, paste0(B, ":", B), it, b])
    C <- sapply(1:2, function(b) R[, paste0(A, ":", B), it, b] - R[, paste0(B, ":", A), it, b])
    Tm <- P - C
    ## shared heat program: mean response of all 16 cells, per block
    G <- sapply(1:2, function(b) rowMeans(R[, , it, b]))
    ## rank-3 kinetic span: shared program at 15, 30, 60 min
    G3 <- lapply(1:2, function(b) sapply(1:3, function(i) rowMeans(R[, , i, b])))
    ## cross-block coefficient (each block's T on the other block's template, averaged)
    k1 <- (sum(Tm[, 1] * G[, 2]) / sum(G[, 1] * G[, 2]) + sum(Tm[, 2] * G[, 1]) / sum(G[, 2] * G[, 1])) / 2
    Tr1 <- Tm - k1 * G
    B3 <- (solve(crossprod(G3[[2]], G3[[1]]), crossprod(G3[[2]], Tm[, 1])) +
           solve(crossprod(G3[[1]], G3[[2]]), crossprod(G3[[1]], Tm[, 2]))) / 2
    Tr3 <- Tm - cbind(G3[[1]] %*% B3, G3[[2]] %*% B3)
    c2 <- amp2(C[, 1], C[, 2]); t2 <- amp2(Tm[, 1], Tm[, 2])
    t2r1 <- amp2(Tr1[, 1], Tr1[, 2]); t2r3 <- amp2(Tr3[, 1], Tr3[, 2])
    kc <- (sum(C[, 1] * G[, 2]) / sum(G[, 1] * G[, 2]) + sum(C[, 2] * G[, 1]) / sum(G[, 2] * G[, 1])) / 2
    out[[length(out) + 1]] <- data.table(cross = paste0(A, "x", B), time = TT[it],
      cis2 = c2, rem2 = t2, share = c2 / (c2 + t2),
      k_rem = k1, k_cis = kc, frac_rem_on_G = 1 - t2r1 / t2,
      share_minus_G = c2 / (c2 + t2r1), frac_rem_on_G3 = 1 - t2r3 / t2, share_minus_G3 = c2 / (c2 + t2r3))
  } }
o <- rbindlist(out)
print(o[, lapply(.SD, function(x) round(x, 3)), by = .(cross, time)])
cat("\nmedians over six crosses\n")
print(o[, .(share = median(share), share_minus_G = median(share_minus_G), share_minus_G3 = median(share_minus_G3),
            frac_rem_on_G = median(frac_rem_on_G), frac_rem_on_G3 = median(frac_rem_on_G3),
            rem2 = median(rem2), cis2 = median(cis2)), by = time][, lapply(.SD, round, 3), by = time])

