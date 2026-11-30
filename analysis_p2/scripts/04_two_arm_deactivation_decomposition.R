#!/usr/bin/env Rscript
# Two-arm conditional decomposition I = (D - M) - (H - W) across in-sample, out-of-sample PKA-as, bidirectional heat-neutral, and RP/RiBi gene sets.
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(edgeR)
})

DEV <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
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

## 2. Load classes and external PKA-as targets
CL05 <- fread(file.path(hsd, "hsf1_epistasis_classes_37_30.tsv"))
U05 <- CL05[, .(k = uniqueN(class), m = uniqueN(method), cls = class[1]), by = gene]
U05[, cls := ifelse(k == 1L & m == 3L, cls, "unassigned")]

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
  l_msn = log2((`1NM-PP1_msn` + 1) / (control_msn + 1))
)]
ext_pka_all <- intersect(ex, Dsol[l_tpk >= 1 & l_msn < 0.5, locus])
msn_267     <- intersect(ex, U05[cls == "Msn24_only", gene])
ext_pka_96  <- setdiff(ext_pka_all, msn_267)
not_ind_strict <- intersect(ex, U05[cls == "not_induced", gene])
not_ind_no_pka <- setdiff(not_ind_strict, ext_pka_all)

## Load RP (130) and Gasch RiBi non-induced (379) exactly matching p2_ncr.R and p2_v10
dge_pub <- calcNormFactors(DGEList(counts = M_ex, group = factor(SM$grp)), method = "TMM")
E_cpm <- cpm(dge_pub, log = TRUE, prior.count = 0.5)

gl <- grep("\tgene\t", readLines(file.path(root, "data/03_reference/Saccharomyces_cerevisiae.R64-1-1.75.gtf"), warn = FALSE), value = TRUE)
nm <- data.table(
  sys = sub('.*gene_id "([^"]+)".*', "\\1", gl),
  std = ifelse(grepl('gene_name "', gl), sub('.*gene_name "([^"]+)".*', "\\1", gl), NA_character_)
)
rp_130 <- intersect(ex, nm[!is.na(std) & grepl("^RP[LS][0-9]", std), unique(sys)])
GS_step27 <- fread(file.path(DEV, "data/genesets/p4_step27_gene_sets.tsv"))
GO <- fread(file.path(DEV, "data/sgd/go_slim_mapping.tab"), header = FALSE, sep = "\t", quote = "")
setnames(GO, c("orf", "gene", "sgdid", "aspect", "term", "goid", "ftype"))
nm2orf_go <- unique(rbind(GO[gene != "", .(gene = toupper(gene), orf)], nm[!is.na(std), .(gene = toupper(std), orf = sys)]), by = "gene")
ribi_step27_all <- unique(c(nm2orf_go[gene %in% toupper(GS_step27[set == "RiBi", gene]), orf],
                            GS_step27[set == "RiBi" & grepl("^Y", gene), gene]))
heat_cls_any <- CL05[class != "not_induced", unique(gene)]
ribi_379 <- intersect(ex, setdiff(ribi_step27_all, heat_cls_any))

wt25 <- rowMeans(E_cpm[, SM[knockout == "Wildtype" & cond == "25_0", sample], drop = FALSE])
wt_lfc_mat <- sapply(c("37_10", "37_30", "42_10", "42_30"), function(cc) {
  rowMeans(E_cpm[, SM[knockout == "Wildtype" & cond == cc, sample], drop = FALSE]) - wt25
})
max_abs_wt_heat <- apply(abs(wt_lfc_mat), 1L, max)
Y <- fread(file.path(root, "data/03_reference/yeastract2019-flat-file.tsv"), header = FALSE, sep = "\t", quote = "")
setnames(Y, c("tf_sys", "tf", "tg_sys", "tg", "pmid", "date", "env", "reg", "ev", "method"))
nit <- Y[tf %in% c("GLN3", "GAT1")]
ncr_orfs <- intersect(nit[ev == "Direct", unique(tg_sys)],
                      nit[ev == "Indirect" & env == "Nitrogen source quality/availability" & reg %in% c("Positive", "N/A"), unique(tg_sys)])
rtg_orfs <- intersect(Y[tf == "RTG3" & ev == "Direct", unique(tg_sys)], Y[tf == "RTG1", unique(tg_sys)])
ribi_go_all <- unique(c(GO[goid %in% c("GO:0042254", "GO:0006364"), orf], ribi_step27_all))
ref_bidir_1342 <- setdiff(not_ind_no_pka[max_abs_wt_heat[not_ind_no_pka] < 1.0],
                          unique(c(rp_130, ribi_go_all, ncr_orfs, rtg_orfs, ext_pka_all)))
ref_rp_exact <- setdiff(not_ind_strict, c(ncr_orfs, rtg_orfs, rp_130))
ref_nonrib   <- setdiff(ref_rp_exact, ribi_go_all)
stopifnot(length(rp_130) == 130L, length(ribi_379) == 379L, length(ref_bidir_1342) == 1342L)

## 3. Replicate-level per-library score two-arm decomposition (df = 40, exact t intervals, zero inter-gene VIF needed)
sets <- list(
  Msn24_only     = list(g = msn_267,                                      ref = not_ind_strict, ref_name = "not_induced_4567"),
  Msn24_only_neu = list(g = msn_267,                                      ref = ref_bidir_1342, ref_name = "bidir_neutral_1342"),
  PKA_as_all111  = list(g = ext_pka_all,                                  ref = not_ind_no_pka, ref_name = "not_induced_exclPKA_4503"),
  PKA_as_out96   = list(g = ext_pka_96,                                   ref = not_ind_no_pka, ref_name = "not_induced_exclPKA_4503"),
  PKA_as_out96_n = list(g = ext_pka_96,                                   ref = ref_bidir_1342, ref_name = "bidir_neutral_1342"),
  redundant      = list(g = intersect(ex, U05[cls == "redundant", gene]), ref = not_ind_strict, ref_name = "not_induced_4567"),
  both_required  = list(g = intersect(ex, U05[cls == "both_required", gene]), ref = not_ind_strict, ref_name = "not_induced_4567"),
  Hsf1_only      = list(g = intersect(ex, U05[cls == "Hsf1_only", gene]), ref = not_ind_strict, ref_name = "not_induced_4567"),
  RP_130         = list(g = rp_130,                                       ref = ref_rp_exact,   ref_name = "not_induced_exclNCR_RTG_RP"),
  RiBi_379       = list(g = ribi_379,                                     ref = ref_nonrib,     ref_name = "not_induced_nonrib")
)

grp_f <- factor(SM$grp)
des <- model.matrix(~ 0 + grp_f); colnames(des) <- levels(grp_f)
tcrit <- qt(0.975, df = 40)

rows <- list()
for (nm_s in names(sets)) {
  sp <- sets[[nm_s]]
  sc <- apply(E_cpm[sp$g, , drop = FALSE], 2L, median) - apply(E_cpm[sp$ref, , drop = FALSE], 2L, median)
  fit1 <- lm(sc ~ 0 + grp_f)
  s2 <- sum(residuals(fit1)^2) / 40
  cf <- setNames(coef(fit1), sub("^grp_f", "", names(coef(fit1))))

  eval_ct <- function(wts) {
    est <- sum(cf[names(wts)] * wts)
    ## Each genotype x condition has n = 3 libraries, so var(contrast) = s2 * sum(wts^2 / 3)
    se  <- sqrt(s2 * sum(wts^2 / 3))
    list(est = est, se = se, lo = est - tcrit * se, hi = est + tcrit * se)
  }

  for (cc in c("25_0", "37_10", "37_30", "42_10", "42_30")) {
    a1 <- eval_ct(setNames(c(1, -1), paste0(c("HSF1.KD__", "Wildtype__"), cc)))
    a2 <- eval_ct(setNames(c(1, -1), paste0(c("Double.KDKO__", "MSN24.KO__"), cc)))
    ix <- eval_ct(setNames(c(1, -1, -1, 1), paste0(c("Double.KDKO__", "HSF1.KD__", "MSN24.KO__", "Wildtype__"), cc)))
    rows[[length(rows) + 1L]] <- data.table(
      set_id = nm_s, n_genes = length(sp$g), reference = sp$ref_name, regime = cc,
      arm1_H_minus_W = round(a1$est, 4), arm1_lo = round(a1$lo, 4), arm1_hi = round(a1$hi, 4),
      arm2_D_minus_M = round(a2$est, 4), arm2_lo = round(a2$lo, 4), arm2_hi = round(a2$hi, 4),
      interaction_I  = round(ix$est, 4), I_lo    = round(ix$lo, 4), I_hi    = round(ix$hi, 4)
    )
  }
  ## Also 37 C 30-vs-10 min deactivation contrast in each arm!
  l_wt <- eval_ct(c("Wildtype__37_30" = 1, "Wildtype__37_10" = -1))
  l_hs <- eval_ct(c("HSF1.KD__37_30" = 1, "HSF1.KD__37_10" = -1))
  l_ms <- eval_ct(c("MSN24.KO__37_30" = 1, "MSN24.KO__37_10" = -1))
  l_db <- eval_ct(c("Double.KDKO__37_30" = 1, "Double.KDKO__37_10" = -1))
  txg1 <- eval_ct(c("HSF1.KD__37_30" = 1, "HSF1.KD__37_10" = -1, "Wildtype__37_30" = -1, "Wildtype__37_10" = 1))
  txg2 <- eval_ct(c("Double.KDKO__37_30" = 1, "Double.KDKO__37_10" = -1, "MSN24.KO__37_30" = -1, "MSN24.KO__37_10" = 1))
  ix_dt <- eval_ct(c("Double.KDKO__37_30" = 1, "Double.KDKO__37_10" = -1,
                     "MSN24.KO__37_30" = -1, "MSN24.KO__37_10" = 1,
                     "HSF1.KD__37_30" = -1, "HSF1.KD__37_10" = 1,
                     "Wildtype__37_30" = 1, "Wildtype__37_10" = -1))
  rows[[length(rows) + 1L]] <- data.table(
    set_id = nm_s, n_genes = length(sp$g), reference = sp$ref_name, regime = "37_30vs10",
    arm1_H_minus_W = round(txg1$est, 4), arm1_lo = round(txg1$lo, 4), arm1_hi = round(txg1$hi, 4),
    arm2_D_minus_M = round(txg2$est, 4), arm2_lo = round(txg2$lo, 4), arm2_hi = round(txg2$hi, 4),
    interaction_I  = round(ix_dt$est, 4), I_lo   = round(ix_dt$lo, 4), I_hi    = round(ix_dt$hi, 4)
  )
}

## 4. Also compute gene-level voom group-means class medians at 37_30 (matching Table 1's exact model!)
v <- voom(dge_pub, des, plot = FALSE)
fit_v <- lmFit(v, des)
CT_g <- cbind(
  H_minus_W_37_30 = setNames(as.numeric(colnames(des) == "HSF1.KD__37_30") - as.numeric(colnames(des) == "Wildtype__37_30"), colnames(des)),
  D_minus_M_37_30 = setNames(as.numeric(colnames(des) == "Double.KDKO__37_30") - as.numeric(colnames(des) == "MSN24.KO__37_30"), colnames(des)),
  M_minus_W_37_30 = setNames(as.numeric(colnames(des) == "MSN24.KO__37_30") - as.numeric(colnames(des) == "Wildtype__37_30"), colnames(des)),
  D_minus_W_37_30 = setNames(as.numeric(colnames(des) == "Double.KDKO__37_30") - as.numeric(colnames(des) == "Wildtype__37_30"), colnames(des)),
  I_37_30 = setNames(as.numeric(colnames(des) == "Double.KDKO__37_30") - as.numeric(colnames(des) == "HSF1.KD__37_30") -
                     as.numeric(colnames(des) == "MSN24.KO__37_30") + as.numeric(colnames(des) == "Wildtype__37_30"), colnames(des))
)
cf_g <- contrasts.fit(fit_v, CT_g)
ni_med <- apply(cf_g$coefficients[not_ind_strict, , drop = FALSE], 2L, median)

gene_rows <- list()
for (cls_nm in c("Msn24_only", "PKA_as_out96", "PKA_as_all111", "redundant", "both_required", "Hsf1_only", "RP_130", "RiBi_379", "not_induced")) {
  gs <- if (cls_nm == "not_induced") not_ind_strict else sets[[cls_nm]]$g
  med_raw <- apply(cf_g$coefficients[gs, , drop = FALSE], 2L, median)
  med_ref <- med_raw - ni_med
  gene_rows[[length(gene_rows) + 1L]] <- data.table(
    class = cls_nm, n_genes = length(gs),
    H_minus_W_raw = round(med_raw["H_minus_W_37_30"], 4),
    D_minus_M_raw = round(med_raw["D_minus_M_37_30"], 4),
    M_minus_W_raw = round(med_raw["M_minus_W_37_30"], 4),
    D_minus_W_raw = round(med_raw["D_minus_W_37_30"], 4),
    I_raw         = round(med_raw["I_37_30"], 4),
    H_minus_W_vs_ref = round(med_ref["H_minus_W_37_30"], 4),
    D_minus_M_vs_ref = round(med_ref["D_minus_M_37_30"], 4),
    M_minus_W_vs_ref = round(med_ref["M_minus_W_37_30"], 4),
    D_minus_W_vs_ref = round(med_ref["D_minus_W_37_30"], 4),
    I_vs_ref         = round(med_ref["I_37_30"], 4)
  )
}

DT_lib  <- rbindlist(rows)
DT_gene <- rbindlist(gene_rows)
fwrite(DT_lib,  file.path(out_dir, "two_arm_deactivation_per_library.tsv"), sep = "\t")
fwrite(DT_gene, file.path(out_dir, "two_arm_deactivation_gene_medians.tsv"), sep = "\t")

cat("=== Replicate-level two-arm decomposition at 37_30 and 37_30vs10 ===\n")
print(DT_lib[regime %in% c("37_30", "37_30vs10")])
cat("\n=== Gene-level group-means class medians at 37_30 ===\n")
print(DT_gene)
