## P2 NCR / RTG / RP class scores and rapamycin calibration. Rule: rules/RULE_P2_NCR.md (hash in rules/RULE_P2_NCR.sha256).
suppressPackageStartupMessages({ library(data.table); library(edgeR) })
root <- ".."; hsd <- file.path(root, "data/02_processed/hsf1"); out <- "out"
CM <- fread(file.path(root, "data/02_processed/count_matrix_aligned.tsv")); gcol <- names(CM)[1]
SM <- fread(file.path(root, "data/01_metadata/sample_mapping.tsv"))
SM[, cond := paste(temperature, time, sep = "_")][, grp := paste(knockout, cond, sep = "__")]
libs <- setdiff(names(CM), gcol); SM <- SM[sample %in% libs]; setkey(SM, sample); SM <- SM[libs]
M <- as.matrix(CM[, ..libs]); rownames(M) <- CM[[gcol]]
dge <- DGEList(M, group = factor(SM$grp)); dge <- calcNormFactors(dge[filterByExpr(dge, group = SM$grp), , keep.lib.sizes = FALSE])
E <- cpm(dge, log = TRUE, prior.count = 0.5)
CLS <- fread(file.path(hsd, "hsf1_epistasis_classes_37_30.tsv"))
U <- CLS[, .(k = uniqueN(class), nm = uniqueN(method), cls = class[1]), by = gene][k == 1L & nm == 3L]
heat_cls <- CLS[class != "not_induced", unique(gene)]
Y <- fread(file.path(root, "data/03_reference/yeastract2019-flat-file.tsv"), header = FALSE, sep = "\t", quote = "")
setnames(Y, c("tf_sys", "tf", "tg_sys", "tg", "pmid", "date", "env", "reg", "ev", "method"))
nit <- Y[tf %in% c("GLN3", "GAT1")]
ncr <- intersect(nit[ev == "Direct", unique(tg_sys)],
                 nit[ev == "Indirect" & env == "Nitrogen source quality/availability" & reg %in% c("Positive", "N/A"), unique(tg_sys)])
rtg <- intersect(Y[tf == "RTG3" & ev == "Direct", unique(tg_sys)], Y[tf == "RTG1", unique(tg_sys)])
gl <- grep("\tgene\t", readLines(file.path(root, "data/03_reference/Saccharomyces_cerevisiae.R64-1-1.75.gtf"), warn = FALSE), value = TRUE)
nm <- data.table(sys = sub('.*gene_id "([^"]+)".*', "\\1", gl), std = ifelse(grepl('gene_name "', gl), sub('.*gene_name "([^"]+)".*', "\\1", gl), NA))
rp <- nm[!is.na(std) & grepl("^RP[LS][0-9]", std), sys]
ex <- rownames(E)
SETS <- list(NCR_all = intersect(ex, ncr), NCR_noheat = intersect(ex, intersect(ncr, U[cls == "not_induced", gene])),
             RTG_noheat = intersect(ex, setdiff(rtg, heat_cls)), RP = intersect(ex, rp))
ref <- setdiff(intersect(ex, U[cls == "not_induced", gene]), c(ncr, rtg, rp))
cat("set sizes:", paste(names(SETS), sapply(SETS, length), collapse = "; "), "| ref", length(ref), "\n")
fwrite(rbindlist(lapply(names(SETS), function(s) data.table(set = s, gene = SETS[[s]], name = nm$std[match(SETS[[s]], nm$sys)]))),
       file.path(out, "p2_ncr_gene_sets.tsv"), sep = "\t")
score <- function(Emat, g, r) apply(Emat[g, , drop = FALSE], 2, median) - apply(Emat[r, , drop = FALSE], 2, median)
CONDS <- c("25_0", "37_10", "37_30", "42_10", "42_30")
RES <- rbindlist(lapply(names(SETS), function(s) {
  D <- data.table(SM[, .(knockout, cond)], z = score(E, SETS[[s]], ref))
  mu <- D[, .(m = mean(z)), by = .(knockout, cond)]
  df <- nrow(D) - nrow(mu); s2 <- D[, var(z) * (.N - 1), by = .(knockout, cond)][, sum(V1)] / df
  m <- function(k, c) mu[knockout == k & cond == c, m]
  rbindlist(lapply(CONDS, function(c) {
    est <- function(k, coef) { v <- sum(coef * sapply(k, m, c = c)); se <- sqrt(s2 * sum(coef^2) / 3); c(v, v - qt(.975, df) * se, v + qt(.975, df) * se) }
    a <- est(c("HSF1.KD", "Wildtype"), c(1, -1)); b <- est(c("Double.KDKO", "MSN24.KO"), c(1, -1))
    r <- est(c("HSF1.KD", "Wildtype", "Double.KDKO", "MSN24.KO"), c(.5, -.5, .5, -.5))
    data.table(set = s, n = length(SETS[[s]]), cond = c, D = a[1], D_lo = a[2], D_hi = a[3], Dp = b[1], Dp_lo = b[2], Dp_hi = b[3],
               r = r[1], r_lo = r[2], r_hi = r[3]) })) }))
## calibration GSE260591
cdir <- "data/gse260591"
fs <- list.files(cdir, "mRNA_WT_Ded1", full.names = TRUE)
cal <- sapply(fs, function(f) { x <- fread(cmd = paste("zcat", shQuote(f))); setNames(x[[2]], sub("_mRNA$", "", x[[1]])) })
colnames(cal) <- ifelse(grepl("_Rap_", basename(fs)), "rap", "ctl")
cd <- DGEList(cal); cd <- calcNormFactors(cd[filterByExpr(cd, group = colnames(cal)), , keep.lib.sizes = FALSE])
Ec <- cpm(cd, log = TRUE, prior.count = 0.5); exc <- rownames(Ec)
CAL <- rbindlist(lapply(names(SETS), function(s) { g <- intersect(SETS[[s]], exc); z <- score(Ec, g, intersect(ref, exc))
  tt <- t.test(z[colnames(Ec) == "rap"], z[colnames(Ec) == "ctl"])
  data.table(set = s, n_cal = length(g), R_full = unname(diff(rev(tt$estimate))), R_lo = tt$conf.int[1], R_hi = tt$conf.int[2]) }))
RES <- merge(RES, CAL, by = "set"); RES[, `:=`(phi = r / R_full, phi_lo = pmin(r_lo, r_hi) / R_full, phi_hi = pmax(r_lo, r_hi) / R_full)][, `:=`(phi_lo = pmin(phi_lo, phi_hi), phi_hi = pmax(phi_lo, phi_hi))]
fwrite(RES, file.path(out, "p2_ncr_class_scores.tsv"), sep = "\t")
print(CAL[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
print(RES[, .(set, cond, D = round(D, 3), Dp = round(Dp, 3), r = round(r, 3), lo = round(r_lo, 3), hi = round(r_hi, 3),
              phi = round(phi, 3), phi_lo = round(phi_lo, 3), phi_hi = round(phi_hi, 3))])
## decision per rule
nh <- RES[set == "NCR_noheat"]; up <- pmax(nh$phi_lo, nh$phi_hi)
cat("RULE: max upper phi (NCR_noheat) =", round(max(up), 3), "; r(37_30) lower =", round(nh[cond == "37_30", r_lo], 3), "\n")
cat("DECISION:", if (all(up < 0.10)) "H2 constrained (<0.10 of full response)" else if (nh[cond == "37_30", r_lo] > 0) "H2 supported" else "unresolved", "\n")
## figure
pdf(file.path(out, "FigS_p2_ncr.pdf"), 7.2, 3.2); par(mfrow = c(1, 3), mar = c(4, 4, 2, 0.5), cex = 0.8)
for (s in c("NCR_noheat", "RTG_noheat", "RP")) { x <- RES[set == s]; xx <- seq_along(CONDS)
  plot(xx, x$r, ylim = range(c(x$r_lo, x$r_hi, x$R_full[1], 0)), xaxt = "n", pch = 19, xlab = "", ylab = "drug contrast r (log2)", main = s)
  axis(1, xx, sub("_", "/", CONDS), las = 2); arrows(xx, x$r_lo, xx, x$r_hi, angle = 90, code = 3, length = 0.03)
  abline(h = 0, lty = 2); abline(h = x$R_full[1], col = "red", lty = 3) }
dev.off()
