#!/usr/bin/env Rscript
# Compositional re-normalization of 37 C / 42 C 10-to-30 min trajectories, alpha-cutoff sensitivity, and 5,053-gene continuous PKA-as association.
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(edgeR)
})

DEV <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
PBL <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
root <- file.path(DEV, "data/p2_tree")
hsd  <- file.path(root, "data/02_processed/hsf1")
out_dir <- file.path(Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", "."), "analysis_p2/results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## 1. Load 60-library count matrix and metadata
CM <- fread(file.path(root, "data/02_processed/count_matrix_aligned.tsv"))
gcol <- names(CM)[1]
SM <- fread(file.path(root, "data/01_metadata/sample_mapping.tsv"))
SM[, cond := paste(temperature, time, sep = "_")][, grp := paste(knockout, cond, sep = "__")]
libs <- setdiff(names(CM), gcol)
SM <- SM[sample %in% libs]; setkey(SM, sample); SM <- SM[libs]
stopifnot(identical(SM$sample, libs), all(SM[, .N, by = grp]$N == 3L))
M <- as.matrix(CM[, ..libs]); rownames(M) <- CM[[gcol]]

dge0 <- DGEList(counts = M, group = factor(SM$grp))
keep <- filterByExpr(dge0, group = SM$grp)
M_ex <- M[keep, ]
ex <- rownames(M_ex)
stopifnot(length(ex) == 6070L)

## Load exclusive classes (alpha = 0.05) and multi-alpha classes (0.01, 0.05, 0.10)
CL05 <- fread(file.path(hsd, "hsf1_epistasis_classes_37_30.tsv"))
U05 <- CL05[, .(k = uniqueN(class), m = uniqueN(method), cls = class[1]), by = gene]
U05[, cls := ifelse(k == 1L & m == 3L, cls, "unassigned")]

## Load Solis PKA-as external targets
rd_solis <- function(f) {
  x <- fread(cmd = paste("zcat", shQuote(f), "| tr '\\r' '\\n'"))
  setnames(x, c("locus", "control", "HS", "1NM-PP1"))
  x[, lapply(.SD, mean), by = locus]
}
tp <- rd_solis(file.path(DEV, "data/solis/GSE108736_tpk123_RNA_C_HS_1NM.txt.gz"))
ms <- rd_solis(file.path(DEV, "data/solis/GSE108736_msn24_RNA_C_HS_1NM.txt.gz"))
Dsol <- merge(tp, ms, by = "locus", suffixes = c("_tpk", "_msn"))[control_tpk >= 10 & control_msn >= 10]
Dsol[, `:=`(
  l_tpk = log2((`1NM-PP1_tpk` + 1) / (control_tpk + 1)),
  l_msn = log2((`1NM-PP1_msn` + 1) / (control_msn + 1)),
  pka_msn_dep = log2((`1NM-PP1_tpk` + 1) / (control_tpk + 1)) - log2((`1NM-PP1_msn` + 1) / (control_msn + 1))
)]
ext_pka_all <- intersect(ex, Dsol[l_tpk >= 1 & l_msn < 0.5, locus])
msn_267     <- intersect(ex, U05[cls == "Msn24_only", gene])
ext_pka_96  <- setdiff(ext_pka_all, msn_267)
stopifnot(length(ext_pka_all) == 111L, length(msn_267) == 267L, length(ext_pka_96) == 96L)

## Build bidirectional heat-neutral reference set (1,342 genes, matching p2_v10_neutral_and_geno.R)
dge_pub <- calcNormFactors(DGEList(counts = M_ex, group = factor(SM$grp)), method = "TMM")
E_pub_cpm <- cpm(dge_pub, log = TRUE, prior.count = 0.5)

gl <- grep("\tgene\t", readLines(file.path(root, "data/03_reference/Saccharomyces_cerevisiae.R64-1-1.75.gtf"), warn = FALSE), value = TRUE)
nm <- data.table(
  sys = sub('.*gene_id "([^"]+)".*', "\\1", gl),
  std = ifelse(grepl('gene_name "', gl), sub('.*gene_name "([^"]+)".*', "\\1", gl), NA_character_)
)
rp_orfs <- nm[!is.na(std) & grepl("^RP[LS][0-9]", std), unique(sys)]
GO <- fread(file.path(DEV, "data/sgd/go_slim_mapping.tab"), header = FALSE, sep = "\t", quote = "")
setnames(GO, c("orf", "gene", "sgdid", "aspect", "term", "goid", "ftype"))
GS_step27 <- fread(file.path(DEV, "data/genesets/p4_step27_gene_sets.tsv"))
nm2orf_go <- unique(rbind(GO[gene != "", .(gene = toupper(gene), orf)], nm[!is.na(std), .(gene = toupper(std), orf = sys)]), by = "gene")
ribi_orfs <- unique(c(GO[goid %in% c("GO:0042254", "GO:0006364"), orf],
                      nm2orf_go[gene %in% toupper(GS_step27[set == "RiBi", gene]), orf],
                      GS_step27[set == "RiBi" & grepl("^Y", gene), gene]))
Y <- fread(file.path(root, "data/03_reference/yeastract2019-flat-file.tsv"), header = FALSE, sep = "\t", quote = "")
setnames(Y, c("tf_sys", "tf", "tg_sys", "tg", "pmid", "date", "env", "reg", "ev", "method"))
nit <- Y[tf %in% c("GLN3", "GAT1")]
ncr_orfs <- intersect(nit[ev == "Direct", unique(tg_sys)],
                      nit[ev == "Indirect" & env == "Nitrogen source quality/availability" & reg %in% c("Positive", "N/A"), unique(tg_sys)])
rtg_orfs <- intersect(Y[tf == "RTG3" & ev == "Direct", unique(tg_sys)], Y[tf == "RTG1", unique(tg_sys)])

wt25 <- rowMeans(E_pub_cpm[, SM[knockout == "Wildtype" & cond == "25_0", sample], drop = FALSE])
wt_lfc_mat <- sapply(c("37_10", "37_30", "42_10", "42_30"), function(cc) {
  rowMeans(E_pub_cpm[, SM[knockout == "Wildtype" & cond == cc, sample], drop = FALSE]) - wt25
})
max_abs_wt_heat <- apply(abs(wt_lfc_mat), 1L, max)
ref_std0 <- setdiff(intersect(ex, U05[cls == "not_induced", gene]), ext_pka_all)
ref_bidir_10 <- setdiff(ref_std0[max_abs_wt_heat[ref_std0] < 1.0], unique(c(rp_orfs, ribi_orfs, ncr_orfs, rtg_orfs, ext_pka_all)))
stopifnot(length(ref_bidir_10) == 1342L)

## Non-responding gene subset for TMM (excluding all genes called induced/responding in any method at 37_30 or 37_10/42)
not_ind_strict <- intersect(ex, U05[cls == "not_induced", gene])

## Helper: fit voom group-means model under a given normalization gene subset
run_voom_time <- function(norm_genes, regime_label) {
  dge_sub <- calcNormFactors(DGEList(counts = M_ex[norm_genes, ]), method = "TMM")
  ## Effective library sizes applied to full 6,070-gene matrix:
  ## TMM scale factor is defined relative to library totals of norm_genes, so effective depth is colSums(M_ex[norm_genes,]) * nf
  dge_full <- DGEList(counts = M_ex, group = factor(SM$grp))
  if (identical(norm_genes, ex)) {
    dge_full <- calcNormFactors(dge_full, method = "TMM")
  } else {
    eff_sub <- colSums(M_ex[norm_genes, ]) * dge_sub$samples$norm.factors
    eff_sub <- eff_sub / exp(mean(log(eff_sub)))
    raw_tot <- colSums(M_ex)
    nf_mapped <- eff_sub / (raw_tot / exp(mean(log(raw_tot))))
    dge_full$samples$norm.factors <- nf_mapped / exp(mean(log(nf_mapped)))
  }
  grp <- factor(SM$grp)
  des <- model.matrix(~ 0 + grp); colnames(des) <- levels(grp)
  v <- voom(dge_full, des, plot = FALSE)
  fit <- lmFit(v, des)

  G <- c("Wildtype", "HSF1.KD", "MSN24.KO", "Double.KDKO")
  e <- function(...) { a <- list(...); ct <- setNames(rep(0, ncol(des)), colnames(des)); for (i in seq(1, length(a), 2)) ct[a[[i]]] <- ct[a[[i]]] + a[[i + 1]]; ct }
  n_ <- function(g, c) paste(g, c, sep = "__")
  CT <- list()
  for (g in G) {
    CT[[paste0("E37|", g)]] <- e(n_(g, "37_10"), 1, n_(g, "25_0"), -1)
    CT[[paste0("L37|", g)]] <- e(n_(g, "37_30"), 1, n_(g, "37_10"), -1)
    CT[[paste0("F37|", g)]] <- e(n_(g, "37_30"), 1, n_(g, "25_0"), -1)
    CT[[paste0("L42|", g)]] <- e(n_(g, "42_30"), 1, n_(g, "42_10"), -1)
  }
  for (T in c("37", "42")) {
    for (g in c("HSF1.KD", "MSN24.KO", "Double.KDKO")) {
      CT[[paste0("TxG", T, "|", g)]] <- CT[[paste0("L", T, "|", g)]] - CT[[paste0("L", T, "|Wildtype")]]
    }
    CT[[paste0("I_", T, "_10")]] <- e(n_("Double.KDKO", paste0(T, "_10")), 1, n_("HSF1.KD", paste0(T, "_10")), -1,
                                      n_("MSN24.KO", paste0(T, "_10")), -1, n_("Wildtype", paste0(T, "_10")), 1)
    CT[[paste0("I_", T, "_30")]] <- e(n_("Double.KDKO", paste0(T, "_30")), 1, n_("HSF1.KD", paste0(T, "_30")), -1,
                                      n_("MSN24.KO", paste0(T, "_30")), -1, n_("Wildtype", paste0(T, "_30")), 1)
    CT[[paste0("I_", T, "_30vs10")]] <- CT[[paste0("I_", T, "_30")]] - CT[[paste0("I_", T, "_10")]]
  }
  CT[["I_25_0"]] <- e(n_("Double.KDKO", "25_0"), 1, n_("HSF1.KD", "25_0"), -1,
                      n_("MSN24.KO", "25_0"), -1, n_("Wildtype", "25_0"), 1)

  CTm <- do.call(cbind, CT)
  cf <- eBayes(contrasts.fit(fit, CTm))

  sets <- list(
    Msn24_only      = msn_267,
    Hsf1_only       = intersect(ex, U05[cls == "Hsf1_only", gene]),
    TF_independent  = intersect(ex, U05[cls == "TF_independent", gene]),
    not_induced     = not_ind_strict,
    neutral_bidir10 = ref_bidir_10,
    PKA_as_all111   = ext_pka_all,
    PKA_as_out96    = ext_pka_96
  )

  rho_of <- function(g) {
    g <- intersect(g, rownames(v))
    if (length(g) > 2000L) { set.seed(1); g <- sample(g, 2000L) }
    interGeneCorrelation(v$E[g, ], des)$correlation
  }
  rhos <- sapply(sets, rho_of)

  rows <- list()
  ni_meds <- apply(cf$coefficients[not_ind_strict, , drop = FALSE], 2L, median)
  for (sn in names(sets)) {
    gs <- sets[[sn]]
    n_g <- length(gs)
    vif <- 1 + (n_g - 1) * max(rhos[[sn]], 0)
    for (cn in colnames(CTm)) {
      idx_g <- match(gs, rownames(cf$coefficients))
      lfcs <- cf$coefficients[idx_g, cn]
      s2v  <- if (length(cf$s2.post) == 1L) rep(cf$s2.post, length(idx_g)) else cf$s2.post[idx_g]
      ses  <- cf$stdev.unscaled[idx_g, cn] * sqrt(s2v)
      med  <- median(lfcs)
      se_adj <- sqrt(vif) * (median(ses) / sqrt(n_g))
      rows[[length(rows) + 1L]] <- data.table(
        regime = regime_label,
        gene_set = sn,
        n_genes = n_g,
        contrast = cn,
        median_lfc = med,
        se_adj = se_adj,
        ci_lo = med - 1.96 * se_adj,
        ci_hi = med + 1.96 * se_adj,
        median_minus_not_induced = med - ni_meds[[cn]],
        vif = vif
      )
    }
  }
  list(summary = rbindlist(rows), coef = cf$coefficients, se = sweep(cf$stdev.unscaled, 1L, sqrt(cf$s2.post), "*"))
}

res_pub   <- run_voom_time(ex, "all_genes_TMM")
res_nores <- run_voom_time(not_ind_strict, "non_responding_TMM")
res_bidir <- run_voom_time(ref_bidir_10, "bidirectional_neutral_TMM")

TC_ALL <- rbind(res_pub$summary, res_nores$summary, res_bidir$summary)
## Sanity check exact reproduction of published -0.787, +0.435, +1.342
chk_wt <- TC_ALL[regime == "all_genes_TMM" & gene_set == "Msn24_only" & contrast == "L37|Wildtype", median_lfc]
chk_kd <- TC_ALL[regime == "all_genes_TMM" & gene_set == "Msn24_only" & contrast == "L37|HSF1.KD", median_lfc]
chk_tx <- TC_ALL[regime == "all_genes_TMM" & gene_set == "Msn24_only" & contrast == "TxG37|HSF1.KD", median_lfc]
cat(sprintf("Check published L37: WT = %+.3f (expect -0.787), HSF1-AA = %+.3f (expect +0.435), TxG = %+.3f (expect +1.342)\n",
            chk_wt, chk_kd, chk_tx))
stopifnot(abs(round(chk_wt, 3) - (-0.787)) < 1e-6, abs(round(chk_kd, 3) - 0.435) < 1e-6, abs(round(chk_tx, 3) - 1.342) < 1e-6)
fwrite(TC_ALL, file.path(out_dir, "timecourse_compositional_renorm.tsv"), sep = "\t")

## Print key time-course comparison across the 3 normalization regimes
cat("\n=== Time-Course (30 vs 10 min at 37 C) Across Normalization Regimes ===\n")
print(TC_ALL[gene_set %in% c("Msn24_only", "PKA_as_all111", "PKA_as_out96", "not_induced") &
             contrast %in% c("L37|Wildtype", "L37|HSF1.KD", "TxG37|HSF1.KD", "I_37_30vs10"),
             .(regime, gene_set, contrast, med = round(median_lfc, 3), lo = round(ci_lo, 3), hi = round(ci_hi, 3),
               vs_NI = round(median_minus_not_induced, 3))])

## =========================================================================
## 2. Alpha threshold sensitivity (0.01, 0.05, 0.10) on I(37_30)
## =========================================================================
old_wd <- getwd(); setwd(PBL)
src77 <- parse(file.path(PBL, "scripts/hsf1/01_epistasis_decomposition.R"))
txt77 <- vapply(src77, function(e) paste(deparse(e), collapse = " "), "")
want77 <- grepl("^(proc|outd|ref|METHODS|gtf|gl|sysn|stdn|nmap|lut|load_comp|classify) <-", txt77)
ANCHOR <- "37_30"; root <- PBL
for (e in src77[want77]) eval(e)
setwd(old_wd)

IX_all <- fread(cmd = paste("zcat", shQuote(file.path(PBL, "data/02_processed/hsf1/p2_offset_origin_genewise.tsv.gz"))))
IX_pub <- IX_all[regime == "all genes (as published)"]
IX_cor <- IX_all[regime != "all genes (as published)"][1:.N]
regimes_ix <- unique(IX_all$regime)
cat("IX regimes:", paste(regimes_ix, collapse = " | "), "\n")

alpha_rows <- list()
for (a in c(0.01, 0.05, 0.10)) {
  ALPHA <- a; environment(classify)$ALPHA <- a
  CLa <- rbindlist(lapply(METHODS, classify))
  Ua <- CLa[, .(k = uniqueN(class), nm = uniqueN(method), cls = class[1]), by = gene]
  Ua[, cls := ifelse(k == 1L & nm == 3L, cls, "unassigned")]
  for (rg in regimes_ix) {
    sub_ix <- merge(IX_all[regime == rg, .(gene, I, se)], Ua[, .(gene, cls)], by = "gene")
    ni_m  <- sub_ix[cls == "not_induced", median(I)]
    tfi_m <- sub_ix[cls == "TF_independent", median(I)]
    for (cl in c("Msn24_only", "Hsf1_only", "redundant", "both_required", "TF_independent", "not_induced")) {
      d <- sub_ix[cls == cl]
      med <- median(d$I)
      ## VIF from published voom residuals
      gs <- intersect(d$gene, ex)
      rho_c <- if (length(gs) >= 5L) {
        if (length(gs) > 2000L) { set.seed(1); gs <- sample(gs, 2000L) }
        grp <- factor(SM$grp); des <- model.matrix(~ 0 + grp)
        interGeneCorrelation(E_pub_cpm[gs, ], des)$correlation
      } else 0
      vif_c <- 1 + (nrow(d) - 1) * max(rho_c, 0)
      se_c <- sqrt(vif_c) * (median(d$se) / sqrt(nrow(d)))
      alpha_rows[[length(alpha_rows) + 1L]] <- data.table(
        alpha = a, regime = rg, cls = cl, n_genes = nrow(d),
        med_I = med, se_vif = se_c,
        vs_zero_lo = med - 1.96 * se_c, vs_zero_hi = med + 1.96 * se_c,
        vs_not_induced = med - ni_m,
        vs_TF_independent = med - tfi_m
      )
    }
  }
}
ALPHA_DT <- rbindlist(alpha_rows)
fwrite(ALPHA_DT, file.path(out_dir, "alpha_threshold_interaction_sensitivity.tsv"), sep = "\t")
cat("\n=== Alpha = 0.01 / 0.05 / 0.10 Interaction Sensitivity (Msn2/4-only) ===\n")
print(ALPHA_DT[cls == "Msn24_only", .(alpha, regime, n_genes, med_I = round(med_I, 3),
                                      vs_NI = round(vs_not_induced, 3), vs_TFi = round(vs_TF_independent, 3))])

## =========================================================================
## 3. Threshold-free continuous Msn2/4 score across all expressed genes + complete 3-way split of 111 PKA-as targets
## =========================================================================
D_cont <- merge(
  Dsol[, .(gene = locus, l_tpk, l_msn, pka_msn_dep)],
  data.table(
    gene = rownames(res_bidir$coef),
    I_25_0_bidir  = res_bidir$coef[, "I_25_0"],
    I_37_10_bidir = res_bidir$coef[, "I_37_10"],
    I_37_30_bidir = res_bidir$coef[, "I_37_30"],
    I_42_30_bidir = res_bidir$coef[, "I_42_30"],
    TxG37_bidir   = res_bidir$coef[, "TxG37|HSF1.KD"],
    I_37_30_pub   = res_pub$coef[, "I_37_30"]
  ),
  by = "gene"
)
D_cont <- merge(D_cont, U05[, .(gene, cls)], by = "gene", all.x = TRUE)

cont_rows <- list()
for (cn in c("I_25_0_bidir", "I_37_10_bidir", "I_37_30_bidir", "I_42_30_bidir", "TxG37_bidir", "I_37_30_pub")) {
  yv <- D_cont[[cn]]
  xv <- D_cont$pka_msn_dep
  sp <- cor.test(xv, yv, method = "spearman", exact = FALSE)
  pr <- cor.test(xv, yv, method = "pearson")
  sl <- coef(lm(yv ~ xv))[2]
  ## Decile contrast: top 5% continuous PKA Msn2/4-dependence score vs middle 50%
  q95 <- quantile(xv, 0.95)
  q25 <- quantile(xv, 0.25); q75 <- quantile(xv, 0.75)
  top5_med <- median(yv[xv >= q95]) - median(yv[xv >= q25 & xv <= q75])
  cont_rows[[length(cont_rows) + 1L]] <- data.table(
    contrast = cn, n_genes = nrow(D_cont),
    spearman_rho = unname(sp$estimate), spearman_p = sp$p.value,
    pearson_r = unname(pr$estimate), pearson_p = pr$p.value,
    ols_slope_per_log2_PKA = unname(sl),
    top5pct_minus_iqr_median = top5_med
  )
}
CONT_DT <- rbindlist(cont_rows)
fwrite(CONT_DT, file.path(out_dir, "continuous_pka_score_association.tsv"), sep = "\t")
cat("\n=== Threshold-Free Continuous PKA-as Msn2/4 Score Association (n =", nrow(D_cont), "genes) ===\n")
print(CONT_DT[, .(contrast, n_genes, rho = round(spearman_rho, 3), r = round(pearson_r, 3),
                  slope = round(ols_slope_per_log2_PKA, 3), top5_diff = round(top5pct_minus_iqr_median, 3))])

## Complete 3-way split of the 111 expressed PKA-as targets (including the 11 unassigned targets!)
PKA111 <- merge(data.table(gene = ext_pka_all), U05[, .(gene, cls)], by = "gene", all.x = TRUE)
PKA111 <- merge(PKA111, IX_pub[, .(gene, I_pub = I, se_pub = se)], by = "gene")
PKA111[, stratum := fifelse(cls == "not_induced", "not_induced_in_37_30 (64)",
                     fifelse(cls == "unassigned", "method_discordant_unassigned (11)",
                             "unanimous_heat_induced (36)"))]
ni_ref_pub <- IX_pub[gene %in% U05[cls == "not_induced", gene], median(I)]
SPLIT111 <- PKA111[, .(
  n_genes = .N,
  med_I_vs_zero = median(I_pub),
  med_I_vs_not_induced = median(I_pub) - ni_ref_pub,
  iqr_lo = quantile(I_pub - ni_ref_pub, 0.25),
  iqr_hi = quantile(I_pub - ni_ref_pub, 0.75)
), by = stratum]
fwrite(SPLIT111, file.path(out_dir, "pka111_complete_stratum_split.tsv"), sep = "\t")
cat("\n=== Complete 3-Way Partition of All 111 Expressed External PKA-as Targets ===\n")
print(SPLIT111)
cat("DONE p2_v11_timecourse_and_sens.R\n")
