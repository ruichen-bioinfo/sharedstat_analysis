## P2: Msn2/4 class defined outside the Mühlhofer data, from Solís et al. 2016 (GSE108736): genes induced >= 2-fold by
## PKA inhibition (1NM-PP1) in TPK1/2/3-as cells but < 1.41-fold in msn2/4 cells (single libraries, expression units as
## deposited). Then the P2 per-library class-minus-reference score and interaction contrasts (as P2 script 107).
## Rules fixed before the run; single-sample definition, so the class is a selection rule, not an inference.
suppressPackageStartupMessages({ library(data.table); library(edgeR) })
rd <- function(f) { x <- fread(cmd = paste("zcat", shQuote(f), "| tr '\\r' '\\n'")); setnames(x, c("locus", "control", "HS", "1NM-PP1")); x[, lapply(.SD, mean), by = locus] }
tp <- rd("data/gse108736/GSE108736_tpk123_RNA_C_HS_1NM.txt.gz"); ms <- rd("data/gse108736/GSE108736_msn24_RNA_C_HS_1NM.txt.gz")
D <- merge(tp, ms, by = "locus", suffixes = c("_tpk", "_msn"))
D <- D[control_tpk >= 10 & control_msn >= 10]
D[, `:=`(l_tpk = log2((`1NM-PP1_tpk` + 1) / (control_tpk + 1)), l_msn = log2((`1NM-PP1_msn` + 1) / (control_msn + 1)),
         h_tpk = log2((HS_tpk + 1) / (control_tpk + 1)), h_msn = log2((HS_msn + 1) / (control_msn + 1)))]
ext <- D[l_tpk >= 1 & l_msn < 0.5, locus]
cat("Solis genes:", nrow(D), "; external Msn2/4 class (1NM-PP1 >= 2x in TPK-as, < 1.41x in msn2/4):", length(ext), "\n")
## P2 data
root <- ".."; CM <- fread(file.path(root, "data/02_processed/count_matrix_aligned.tsv")); gcol <- names(CM)[1]
SM <- fread(file.path(root, "data/01_metadata/sample_mapping.tsv")); SM[, cond := paste(temperature, time, sep = "_")][, grp := paste(knockout, cond, sep = "__")]
libs <- setdiff(names(CM), gcol); SM <- SM[sample %in% libs]; setkey(SM, sample); SM <- SM[libs]
M <- as.matrix(CM[, ..libs]); rownames(M) <- CM[[gcol]]
dge <- DGEList(M, group = factor(SM$grp)); dge <- calcNormFactors(dge[filterByExpr(dge, group = SM$grp), , keep.lib.sizes = FALSE])
E <- cpm(dge, log = TRUE, prior.count = 0.5)
CLS <- fread(file.path(root, "data/02_processed/hsf1/hsf1_epistasis_classes_37_30.tsv"))
U <- CLS[, .(k = uniqueN(class), nm = uniqueN(method), cls = class[1]), by = gene][k == 1L & nm == 3L]
ref0 <- intersect(rownames(E), U[cls == "not_induced", gene])
msn_p2 <- U[cls == "Msn24_only", gene]
SETS <- list(ext_all = intersect(rownames(E), ext),
             ext_not_in_P2_Msn = intersect(rownames(E), setdiff(ext, msn_p2)),
             P2_Msn24_only = intersect(rownames(E), msn_p2))
ref <- setdiff(ref0, ext)
cat("overlap external class with P2 Msn24_only:", length(intersect(ext, msn_p2)), "of", length(SETS$ext_all), "; P2 class size", length(SETS$P2_Msn24_only), "\n")
cat("external class members in P2 classes:\n"); print(table(U[gene %in% ext, cls]))
G4 <- c("Double.KDKO", "HSF1.KD", "MSN24.KO", "Wildtype")
OUT <- rbindlist(lapply(names(SETS), function(s) { g <- SETS[[s]]
  sc <- apply(E[g, ], 2, median) - apply(E[ref, ], 2, median)
  Dd <- data.table(SM[, .(knockout, cond)], score = sc); mu <- Dd[, .(m = mean(score)), by = .(knockout, cond)]
  df <- nrow(Dd) - nrow(mu); s2 <- Dd[, var(score) * (.N - 1), by = .(knockout, cond)][, sum(V1)] / df
  m <- function(k, c) mu[knockout == k & cond == c, m]
  est <- function(k, c, coef) { v <- sum(coef * mapply(m, k, c)); se <- sqrt(s2 * sum(coef^2) / 3); c(v, v - qt(.975, df) * se, v + qt(.975, df) * se) }
  I <- function(c) list(k = G4, c = rep(c, 4), coef = c(1, -1, -1, 1))
  rows <- list(`I(37/30)` = I("37_30"), `I(37/10)` = I("37_10"), `I(42/30)` = I("42_30"), `I(25)` = I("25_0"),
               `I(37/30)-I(42/30)` = list(k = c(G4, G4), c = c(rep("37_30", 4), rep("42_30", 4)), coef = c(1, -1, -1, 1, -1, 1, 1, -1)),
               `(H-W)37/30-(H-W)37/10` = list(k = c("HSF1.KD", "Wildtype", "HSF1.KD", "Wildtype"), c = c("37_30", "37_30", "37_10", "37_10"), coef = c(1, -1, -1, 1)))
  rbindlist(lapply(names(rows), function(r) { w <- rows[[r]]; e <- est(w$k, w$c, w$coef); data.table(set = s, n = length(g), estimand = r, est = e[1], lo = e[2], hi = e[3]) })) }))
fwrite(OUT, "out/p2_external_msn.tsv", sep = "\t"); fwrite(data.table(gene = ext), "out/p2_external_msn_genes.tsv")
print(OUT[, .(set, n, estimand, est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3))])
