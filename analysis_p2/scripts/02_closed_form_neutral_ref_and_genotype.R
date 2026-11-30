#!/usr/bin/env Rscript
# Closed-form compositional dilution law Delta_I_comp, bidirectional heat-neutral reference sets, 60-library count genotype check, and RP/RiBi rapamycin calibration.
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
})

DEV <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
PBL <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
root <- file.path(DEV, "data/p2_tree")
hsd  <- file.path(root, "data/02_processed/hsf1")
out_dir <- file.path(Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", "."), "analysis_p2/results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Load 60-library count matrix & metadata (GSE179258, Muhlhofer et al. 2019)
CM <- fread(file.path(root, "data/02_processed/count_matrix_aligned.tsv"))
gcol <- names(CM)[1]
SM <- fread(file.path(root, "data/01_metadata/sample_mapping.tsv"))
SM[, cond := paste(temperature, time, sep = "_")][, grp := paste(knockout, cond, sep = "__")]
libs <- setdiff(names(CM), gcol)
SM <- SM[sample %in% libs]; setkey(SM, sample); SM <- SM[libs]
M <- as.matrix(CM[, ..libs]); rownames(M) <- CM[[gcol]]

dge_pub <- DGEList(M, group = factor(SM$grp))
dge_pub <- calcNormFactors(dge_pub[filterByExpr(dge_pub, group = SM$grp), , keep.lib.sizes = FALSE])
E_pub <- cpm(dge_pub, log = TRUE, prior.count = 0.5)
ex <- rownames(E_pub)

## Load class definitions, GO slim (RiBi GO:0042254), GTF names, YEASTRACT NCR/RTG, and Solis PKA-as
CLS <- fread(file.path(hsd, "hsf1_epistasis_classes_37_30.tsv"))
U <- CLS[, .(k = uniqueN(class), nm = uniqueN(method), cls = class[1]), by = gene][k == 1L & nm == 3L]
heat_cls_any <- CLS[class != "not_induced", unique(gene)]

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
ribi_orfs <- unique(c(
  GO[goid %in% c("GO:0042254", "GO:0006364"), orf],
  nm2orf_go[gene %in% toupper(GS_step27[set == "RiBi", gene]), orf],
  GS_step27[set == "RiBi" & grepl("^Y", gene), gene]
))

Y <- fread(file.path(root, "data/03_reference/yeastract2019-flat-file.tsv"), header = FALSE, sep = "\t", quote = "")
setnames(Y, c("tf_sys", "tf", "tg_sys", "tg", "pmid", "date", "env", "reg", "ev", "method"))
nit <- Y[tf %in% c("GLN3", "GAT1")]
ncr_orfs <- intersect(
  nit[ev == "Direct", unique(tg_sys)],
  nit[ev == "Indirect" & env == "Nitrogen source quality/availability" & reg %in% c("Positive", "N/A"), unique(tg_sys)]
)
rtg_orfs <- intersect(Y[tf == "RTG3" & ev == "Direct", unique(tg_sys)], Y[tf == "RTG1", unique(tg_sys)])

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
ext_pka <- Dsol[l_tpk >= 1 & l_msn < 0.5, locus]

## =========================================================================
## Part 1: Closed-form compositional dilution law Delta_I_comp
## =========================================================================
## (a) Exact 493 responding genes of Figure 4a (p2_library_share.tsv)
## (b) All 1,493 method-unanimous genes outside not_induced (493 + 689 TF-indep + 311 unassigned)
## (c) All genes called outside not_induced by any of the three methods
LS493 <- fread(file.path(PBL, "data/02_processed/hsf1/p2_library_share.tsv"))
resp_493 <- U[cls %in% c("Hsf1_only", "Msn24_only", "both_required", "redundant"), gene]
resp_unanimous <- U[cls != "not_induced", gene]
lib_totals <- colSums(M[ex, ])
share_dt <- data.table(
  sample = libs,
  knockout = SM$knockout,
  cond = SM$cond,
  s_unan = colSums(M[intersect(ex, resp_unanimous), ]) / lib_totals,
  s_any  = colSums(M[intersect(ex, heat_cls_any), ]) / lib_totals
)
cf_rows <- list()
for (cc in c("25_0", "37_10", "37_30", "42_10", "42_30")) {
  ls_sub <- LS493[cond == cc]
  setkey(ls_sub, genotype)
  sW4 <- ls_sub["Wildtype", share]; sH4 <- ls_sub["HSF1.KD", share]
  sM4 <- ls_sub["MSN24.KO", share]; sD4 <- ls_sub["Double.KDKO", share]
  delta_I_comp_493 <- log2(((1 - sD4) * (1 - sW4)) / ((1 - sH4) * (1 - sM4)))

  sub <- share_dt[cond == cc, .(s_u = mean(s_unan), s_a = mean(s_any)), by = knockout]
  setkey(sub, knockout)
  sW <- sub["Wildtype", s_u]; sH <- sub["HSF1.KD", s_u]
  sM <- sub["MSN24.KO", s_u]; sD <- sub["Double.KDKO", s_u]
  nonadd_s <- sD - sH - sM + sW
  delta_I_comp_u <- log2(((1 - sD) * (1 - sW)) / ((1 - sH) * (1 - sM)))
  sWa <- sub["Wildtype", s_a]; sHa <- sub["HSF1.KD", s_a]
  sMa <- sub["MSN24.KO", s_a]; sDa <- sub["Double.KDKO", s_a]
  delta_I_comp_a <- log2(((1 - sDa) * (1 - sWa)) / ((1 - sHa) * (1 - sMa)))
  cf_rows[[length(cf_rows) + 1L]] <- data.table(
    cond = cc,
    n_493 = length(resp_493),
    s_W_493 = sW4, s_H_493 = sH4, s_M_493 = sM4, s_D_493 = sD4,
    share_nonadd_493 = sD4 - sH4 - sM4 + sW4,
    delta_I_comp_493 = delta_I_comp_493,
    n_nonref_unan = length(intersect(ex, resp_unanimous)),
    s_W_unan = sW, s_H_unan = sH, s_M_unan = sM, s_D_unan = sD,
    share_nonadd_unan = nonadd_s,
    delta_I_comp_unan = delta_I_comp_u,
    n_nonref_any = length(intersect(ex, heat_cls_any)),
    s_W_any = sWa, s_H_any = sHa, s_M_any = sMa, s_D_any = sDa,
    share_nonadd_any = sDa - sHa - sMa + sWa,
    delta_I_comp_any = delta_I_comp_a
  )
}
CF_DT <- rbindlist(cf_rows)
fwrite(CF_DT, file.path(out_dir, "closed_form_compositional_law.tsv"), sep = "\t")

## =========================================================================
## Part 2: Strictly bidirectional heat-neutral reference class sensitivity
## =========================================================================
wt25 <- rowMeans(E_pub[, SM[knockout == "Wildtype" & cond == "25_0", sample], drop = FALSE])
wt_heat_conds <- c("37_10", "37_30", "42_10", "42_30")
wt_lfc_mat <- sapply(wt_heat_conds, function(cc) {
  rowMeans(E_pub[, SM[knockout == "Wildtype" & cond == cc, sample], drop = FALSE]) - wt25
})
max_abs_wt_heat <- apply(abs(wt_lfc_mat), 1L, max)
min_wt_heat     <- apply(wt_lfc_mat, 1L, min)

ref_std0 <- setdiff(intersect(ex, U[cls == "not_induced", gene]), ext_pka)
exclude_growth_sets <- unique(c(rp_orfs, ribi_orfs, ncr_orfs, rtg_orfs, ext_pka))
ref_bidir_10 <- setdiff(ref_std0[max_abs_wt_heat[ref_std0] < 1.0], exclude_growth_sets)
ref_bidir_05 <- setdiff(ref_std0[max_abs_wt_heat[ref_std0] < 0.5], exclude_growth_sets)

## Also compute TMM factors strictly on ref_bidir_10 (excluding ALL induced AND repressed/RP/RiBi genes!)
nf_bidir <- calcNormFactors(M[ref_bidir_10, ], method = "TMM")
eff_lib_bidir <- colSums(M[ex, ]) * nf_bidir
E_bidir_tmm <- log2(sweep(M[ex, ] + 0.5, 2L, eff_lib_bidir + 1.0, "/") * 1e6)

msn_p2 <- intersect(ex, U[cls == "Msn24_only", gene])
TARGET_SETS <- list(
  P2_Msn24_only      = msn_p2,
  Solis_PKA_all111   = intersect(ex, ext_pka),
  Solis_PKA_out96    = intersect(ex, setdiff(ext_pka, msn_p2))
)
REF_REGIMES <- list(
  std_not_induced_pubTMM  = list(E = E_pub, ref = ref_std0),
  bidir_lt1.0_noRPRiBi    = list(E = E_pub, ref = ref_bidir_10),
  bidir_lt0.5_noRPRiBi    = list(E = E_pub, ref = ref_bidir_05),
  bidir_lt1.0_neutralTMM  = list(E = E_bidir_tmm, ref = ref_bidir_10)
)

G4 <- c("Double.KDKO", "HSF1.KD", "MSN24.KO", "Wildtype")
eval_contrasts <- function(Emat, g_set, r_set, set_lbl, reg_lbl) {
  sc <- apply(Emat[g_set, , drop = FALSE], 2L, median) - apply(Emat[r_set, , drop = FALSE], 2L, median)
  Dd <- data.table(SM[, .(knockout, cond)], score = sc)
  mu <- Dd[, .(m = mean(score)), by = .(knockout, cond)]
  df <- nrow(Dd) - nrow(mu)
  s2 <- Dd[, var(score) * (.N - 1L), by = .(knockout, cond)][, sum(V1)] / df
  m_fn <- function(k, c) mu[knockout == k & cond == c, m]
  est_fn <- function(k, c, coef) {
    v <- sum(coef * mapply(m_fn, k, c))
    se <- sqrt(s2 * sum(coef^2) / 3)
    c(v, v - qt(0.975, df) * se, v + qt(0.975, df) * se)
  }
  I_spec <- function(cc) list(k = G4, c = rep(cc, 4L), coef = c(1, -1, -1, 1))
  specs <- list(
    `I(25/0)`  = I_spec("25_0"),
    `I(37/10)` = I_spec("37_10"),
    `I(37/30)` = I_spec("37_30"),
    `I(42/30)` = I_spec("42_30"),
    `I(37/30)-I(42/30)` = list(k = c(G4, G4), c = c(rep("37_30", 4L), rep("42_30", 4L)), coef = c(1, -1, -1, 1, -1, 1, 1, -1))
  )
  rbindlist(lapply(names(specs), function(nm_c) {
    w <- specs[[nm_c]]
    e <- est_fn(w$k, w$c, w$coef)
    data.table(
      target_set = set_lbl, n_target = length(g_set),
      ref_regime = reg_lbl, n_ref = length(r_set),
      estimand = nm_c, est = e[1], lo = e[2], hi = e[3]
    )
  }))
}

bidir_rows <- list()
for (ts in names(TARGET_SETS)) {
  for (rg in names(REF_REGIMES)) {
    bidir_rows[[length(bidir_rows) + 1L]] <- eval_contrasts(
      REF_REGIMES[[rg]]$E, TARGET_SETS[[ts]], REF_REGIMES[[rg]]$ref, ts, rg
    )
  }
}
BIDIR_DT <- rbindlist(bidir_rows)
## Verify exact match with p2_external_msn.tsv on std_not_induced_pubTMM!
prev_ext <- fread(file.path(DEV, "out/p2_external_msn.tsv"))
stopifnot(
  abs(BIDIR_DT[target_set == "Solis_PKA_out96" & ref_regime == "std_not_induced_pubTMM" & estimand == "I(37/30)", est] -
      prev_ext[set == "ext_not_in_P2_Msn" & estimand == "I(37/30)", est]) < 1e-12
)
fwrite(BIDIR_DT, file.path(out_dir, "bidirectional_neutral_ref_sensitivity.tsv"), sep = "\t")

## =========================================================================
## Part 3: Direct 60-library RNA-seq genotype check (FPR1, MSN2, MSN4, HSF1, TOR1)
## =========================================================================
chk_genes <- data.table(
  symbol = c("FPR1", "MSN2", "MSN4", "HSF1", "TOR1"),
  orf    = c("YNL135C", "YMR037C", "YKL062W", "YGL073W", "YJR066W")
)
stopifnot(all(chk_genes$orf %in% rownames(M)))
raw_cpm_all <- sweep(M, 2L, colSums(M), "/") * 1e6

geno_lib_rows <- list()
for (i in seq_len(nrow(chk_genes))) {
  gg <- chk_genes$orf[i]; sy <- chk_genes$symbol[i]
  geno_lib_rows[[i]] <- data.table(
    symbol = sy, orf = gg, sample = libs,
    knockout = SM$knockout, cond = SM$cond,
    raw_count = as.integer(M[gg, libs]),
    cpm = as.numeric(raw_cpm_all[gg, libs])
  )
}
GENO_LIB <- rbindlist(geno_lib_rows)
GENO_SUM <- GENO_LIB[, .(
  n_libs = .N,
  min_count = min(raw_count),
  median_count = as.numeric(median(raw_count)),
  max_count = max(raw_count),
  mean_cpm = round(mean(cpm), 2),
  min_cpm = round(min(cpm), 2),
  max_cpm = round(max(cpm), 2)
), by = .(symbol, orf, knockout)]
fwrite(GENO_LIB, file.path(out_dir, "gse179258_genotype_60libs.tsv"), sep = "\t")
fwrite(GENO_SUM, file.path(out_dir, "gse179258_genotype_summary.tsv"), sep = "\t")

## =========================================================================
## Part 4: 5-condition RiBi & RP (n = 130) trajectories + GSE260591 calibration
##         (preserving exact p2_ncr.R reference class for RP so R_full = -3.77, r(25_0) = -0.01, r(37_30) = -3.59)
## =========================================================================
ribi_step27 <- unique(c(
  nm2orf_go[gene %in% toupper(GS_step27[set == "RiBi", gene]), orf],
  GS_step27[set == "RiBi" & grepl("^Y", gene), gene]
))
ref_rp_exact <- setdiff(intersect(ex, U[cls == "not_induced", gene]), c(ncr_orfs, rtg_orfs, rp_orfs))
ref_ribi     <- setdiff(ref_rp_exact, ribi_orfs)
DRUG_SETS <- list(
  RP          = list(g = intersect(ex, rp_orfs), ref = ref_rp_exact),
  RiBi_step27 = list(g = intersect(ex, setdiff(ribi_step27, heat_cls_any)), ref = ref_ribi),
  RiBi_GO     = list(g = intersect(ex, setdiff(ribi_orfs, heat_cls_any)), ref = ref_ribi)
)
score_med <- function(Emat, g, r) apply(Emat[g, , drop = FALSE], 2L, median) - apply(Emat[r, , drop = FALSE], 2L, median)
CONDS5 <- c("25_0", "37_10", "37_30", "42_10", "42_30")

## GSE260591 calibration
cdir <- file.path(DEV, "data/gse260591")
fs <- list.files(cdir, "mRNA_WT_Ded1", full.names = TRUE)
cal_mat <- sapply(fs, function(f) {
  x <- fread(cmd = paste("zcat", shQuote(f)))
  setNames(x[[2]], sub("_mRNA$", "", x[[1]]))
})
colnames(cal_mat) <- ifelse(grepl("_Rap_", basename(fs)), "rap", "ctl")
cd <- DGEList(cal_mat)
cd <- calcNormFactors(cd[filterByExpr(cd, group = colnames(cal_mat)), , keep.lib.sizes = FALSE])
Ec <- cpm(cd, log = TRUE, prior.count = 0.5); exc <- rownames(Ec)

cal_rows <- lapply(names(DRUG_SETS), function(s) {
  g <- intersect(DRUG_SETS[[s]]$g, exc)
  r <- intersect(DRUG_SETS[[s]]$ref, exc)
  z <- score_med(Ec, g, r)
  tt <- t.test(z[colnames(Ec) == "rap"], z[colnames(Ec) == "ctl"])
  data.table(set = s, n_cal = length(g), R_full = unname(diff(rev(tt$estimate))), R_lo = tt$conf.int[1], R_hi = tt$conf.int[2])
})
CAL_RIBI <- rbindlist(cal_rows)

traj_rows <- list()
contrast_rows <- list()
for (s in names(DRUG_SETS)) {
  gs <- DRUG_SETS[[s]]$g; rs <- DRUG_SETS[[s]]$ref
  z <- score_med(E_pub, gs, rs)
  D <- data.table(SM[, .(knockout, cond)], z = z)
  mu <- D[, .(mean_z = mean(z), sd_z = sd(z)), by = .(knockout, cond)]
  mu[, `:=`(set = s, n_genes = length(gs))]
  traj_rows[[length(traj_rows) + 1L]] <- mu

  df <- nrow(D) - nrow(mu)
  s2 <- D[, var(z) * (.N - 1L), by = .(knockout, cond)][, sum(V1)] / df
  m_fn <- function(k, c) mu[knockout == k & cond == c, mean_z]
  for (cc in CONDS5) {
    est_c <- function(k, coef) {
      v <- sum(coef * sapply(k, m_fn, c = cc))
      se <- sqrt(s2 * sum(coef^2) / 3)
      c(v, v - qt(0.975, df) * se, v + qt(0.975, df) * se)
    }
    a <- est_c(c("HSF1.KD", "Wildtype"), c(1, -1))
    b <- est_c(c("Double.KDKO", "MSN24.KO"), c(1, -1))
    r <- est_c(c("HSF1.KD", "Wildtype", "Double.KDKO", "MSN24.KO"), c(0.5, -0.5, 0.5, -0.5))
    I_int <- est_c(c("Double.KDKO", "HSF1.KD", "MSN24.KO", "Wildtype"), c(1, -1, -1, 1))
    contrast_rows[[length(contrast_rows) + 1L]] <- data.table(
      set = s, n = length(gs), cond = cc,
      D = a[1], D_lo = a[2], D_hi = a[3],
      Dp = b[1], Dp_lo = b[2], Dp_hi = b[3],
      r = r[1], r_lo = r[2], r_hi = r[3],
      I_int = I_int[1], I_lo = I_int[2], I_hi = I_int[3]
    )
  }
}
TRAJ_RIBI <- rbindlist(traj_rows)
CONT_RIBI <- merge(rbindlist(contrast_rows), CAL_RIBI, by = "set")
fwrite(TRAJ_RIBI, file.path(out_dir, "rp_ribi_5cond_trajectories.tsv"), sep = "\t")
fwrite(CONT_RIBI, file.path(out_dir, "rp_ribi_5cond_contrasts.tsv"), sep = "\t")

cat("=== Part 1: Closed-form compositional dilution law ===\n")
print(CF_DT[, .(cond, s_W = round(s_W_unan, 3), s_H = round(s_H_unan, 3), s_M = round(s_M_unan, 3), s_D = round(s_D_unan, 3),
                nonadd_unan = round(share_nonadd_unan, 4), dI_unan = round(delta_I_comp_unan, 4),
                nonadd_any = round(share_nonadd_any, 4), dI_any = round(delta_I_comp_any, 4))])

cat("\n=== Part 2: Strictly bidirectional heat-neutral reference sensitivity (I(37/30)) ===\n")
print(BIDIR_DT[estimand %in% c("I(37/30)", "I(37/30)-I(42/30)"),
               .(target_set, n_target, ref_regime, n_ref, estimand, est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3))])

cat("\n=== Part 3: 60-library RNA-seq genotype check ===\n")
print(GENO_SUM)

cat("\n=== Part 4: RP vs RiBi rapamycin calibration & 5-condition drug contrasts ===\n")
print(CONT_RIBI[, .(set, n, cond, R_full = round(R_full, 2), D = round(D, 2), Dp = round(Dp, 2),
                    r = round(r, 2), r_lo = round(r_lo, 2), r_hi = round(r_hi, 2))])
