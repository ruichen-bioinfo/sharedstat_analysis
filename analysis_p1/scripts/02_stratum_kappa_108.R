#!/usr/bin/env Rscript
# Per-stratum arm-error covariance kappa across 108 Fay et al. (2023) strata and unequal-variance Helmert verification.
suppressPackageStartupMessages({
  library(data.table)
  library(edgeR)
})

BASE_DIR <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
PBL_ROOT <- BASE_DIR
DEV_ROOT <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
library(sharedstat)
OUT_DIR <- file.path(Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", "."), "analysis_p1/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

for (rf in sort(list.files(PKG_R, pattern = "\\.R$", full.names = TRUE))) source(rf)

## =========================================================================
## Part 1: Verify Proposition 7b (exact heteroscedastic k-replicate Helmert MS)
## =========================================================================
set.seed(20261112L)
n_sim_genes <- 200000L
sig_true <- rnorm(n_sim_genes, sd = 1.2)
sd_reps <- c(0.4, 0.5, 1.3)  # strongly heteroscedastic 3-replicate design (mimicking HEK293 rep3 noise)
M_het <- cbind(
  sig_true + rnorm(n_sim_genes, sd = sd_reps[1]),
  sig_true + rnorm(n_sim_genes, sd = sd_reps[2]),
  sig_true + rnorm(n_sim_genes, sd = sd_reps[3])
)
h_true_123 <- var(sig_true) / (var(sig_true) + sum(sd_reps^2) / 9)
h_true_12  <- var(sig_true) / (var(sig_true) + sum(sd_reps[1:2]^2) / 4)
fit_123 <- reliability_from_replicates(M_het)
fit_12  <- reliability_from_replicates(M_het[, 1:2])

## Exact algebraic matrix trace check on H'H = I_k - (1/k) 1 1'
for (k_chk in c(2L, 3L, 4L, 5L, 8L)) {
  raw_H <- stats::contr.helmert(k_chk)
  H_helm <- t(sweep(raw_H, 2L, sqrt(colSums(raw_H^2)), "/")) / sqrt(k_chk)
  D_sig <- diag(seq_len(k_chk)^1.7)
  lhs <- sum(diag(H_helm %*% D_sig %*% t(H_helm))) / (k_chk - 1L)
  rhs <- sum(diag(D_sig)) / (k_chk^2)
  stopifnot(abs(lhs - rhs) < 1e-15)
}
stopifnot(abs(fit_123$h - h_true_123) < 0.003, abs(fit_12$h - h_true_12) < 0.003, fit_123$h < fit_12$h)
cat(sprintf("[Prop 7b] Verified exact heteroscedastic identity: h_12=%.4f (true %.4f) > h_123=%.4f (true %.4f), pairwise_spread=%.4f\n",
            fit_12$h, h_true_12, fit_123$h, h_true_123, fit_123$h_pairwise_spread))

## =========================================================================
## Part 2: Per-stratum-timepoint kappa across all 108 Fay cells
## =========================================================================
ext <- file.path(PBL_ROOT, "data/03_external/fay2023")
csd <- file.path(PBL_ROOT, "data/02_processed/crossspecies")
hsd <- file.path(PBL_ROOT, "data/02_processed/hsf1")

ANCHOR <- "37_30"
HYB    <- c("ScxSp", "ScxSk", "ScxSu", "SpxSk", "SpxSu", "SkxSu")
TP     <- c(15L, 30L, 60L)
PRIOR  <- 2
MINCPM <- 1

dat    <- read.csv(file.path(ext, "htseq.ortho.csv"))
design <- read.csv(file.path(ext, "design.csv"))
one    <- dat$one == 1
stopifnot(sum(one) == 5121L)
cts    <- as.matrix(dat[one, -(1:14)])
rownames(cts) <- dat$HOG[one]

D <- as.data.table(design)
D[, col := Name]
D[, num := as.integer(sub("^[A-Za-z]+", "", Name))]
D[, block := fifelse(num <= 32L, "block1", "block2")]
H <- D[Strain %in% HYB & Condition == "heat"]
H[, Time := as.integer(Time)]
POL <- data.table(hybrid = HYB, a1 = substr(HYB, 1, 2), a2 = substr(HYB, 4, 5))

HB <- fread(file.path(csd, "hog_to_scer.tsv"))
CS <- fread(file.path(hsd, sprintf("hsf1_core_set_%s.tsv", ANCHOR)))
CL <- fread(file.path(hsd, sprintf("hsf1_epistasis_classes_%s.tsv", ANCHOR)))
UC <- dcast(CL[, .(gene, method, class)], gene ~ method, value.var = "class")
UC[, unanimous := fifelse(DESeq2 == edgeR & edgeR == limma, DESeq2, NA_character_)]
map_hog <- function(g) {
  h <- HB[Name %in% g | sys %in% g, unique(gene)]
  h[h %in% rownames(cts)]
}
STRATA <- list(
  Hsf1_core      = CS[set == "Hsf1_core_unanimous", gene],
  Hsf1_joint     = CS[set == "Hsf1_joint_candidate", gene],
  Msn24_only     = UC[unanimous == "Msn24_only", gene],
  TF_independent = UC[unanimous == "TF_independent", gene],
  other_induced  = UC[unanimous %in% c("Msn24_only", "TF_independent"), gene],
  not_induced    = UC[unanimous == "not_induced", gene]
)
HOGS <- lapply(STRATA, map_hog)
stopifnot(setequal(HOGS$other_induced, union(HOGS$Msn24_only, HOGS$TF_independent)))

BLOCKS <- list()
for (g in HYB) {
  hs <- H[Strain == g][order(Allele, block, Time)]
  a1 <- POL[hybrid == g, a1]; a2 <- POL[hybrid == g, a2]
  m  <- cts[, hs$col, drop = FALSE]
  y  <- calcNormFactors(DGEList(counts = m), method = "TMM")
  lcpm <- cpm(y, log = TRUE, prior.count = PRIOR)
  cpm_raw <- cpm(y)
  k1 <- rowSums(cpm_raw[, hs[Allele == a1, col], drop = FALSE] >= MINCPM) >= 4L
  k2 <- rowSums(cpm_raw[, hs[Allele == a2, col], drop = FALSE] >= MINCPM) >= 4L
  keep <- k1 & k2
  gv <- function(al, bk, t) {
    cc <- hs[Allele == al & block == bk & Time == t, col]
    stopifnot(length(cc) == 1L)
    lcpm[, cc]
  }
  for (t in TP) {
    BLOCKS[[length(BLOCKS) + 1L]] <- data.table(
      hog = rownames(lcpm), hybrid = g, time = t, keep = keep,
      rA1 = gv(a1, "block1", t) - gv(a1, "block1", 0L),
      rA2 = gv(a1, "block2", t) - gv(a1, "block2", 0L),
      rB1 = gv(a2, "block1", t) - gv(a2, "block1", 0L),
      rB2 = gv(a2, "block2", t) - gv(a2, "block2", 0L)
    )
  }
}
BLOCKS <- rbindlist(BLOCKS)
setkey(BLOCKS, hybrid, time)

HADJ <- fread(file.path(hsd, "p1_reference_arm_h_adjusted.tsv"))
REV0 <- fread(file.path(hsd, "p1_reversal_counts_adjusted.tsv"))

rows_108 <- list()
for (i in seq_len(nrow(HADJ))) {
  st <- HADJ$stratum[i]; hb <- HADJ$hybrid[i]; tm <- HADJ$time[i]
  gg <- HOGS[[st]]
  sub <- BLOCKS[.(hb, tm)][hog %in% gg & keep == TRUE & is.finite(rA1) & is.finite(rA2) & is.finite(rB1) & is.finite(rB2)]
  rb <- reliability_from_blocks(sub$rA1, sub$rA2, center = TRUE)
  kb <- kappa_from_blocks(sub$rA1, sub$rA2, sub$rB1, sub$rB2, per = "mean")
  stopifnot(nrow(sub) == HADJ$n_genes[i], abs(rb$h - HADJ$h[i]) < 1e-13)
  rows_108[[i]] <- data.table(
    stratum = st, hybrid = hb, time = tm, n_genes = nrow(sub),
    h = HADJ$h[i], lo = HADJ$lo[i], hi = HADJ$hi[i],
    lo_adj2 = pmax(0, HADJ$h[i] - sqrt(HADJ$vif2[i]) * (HADJ$h[i] - HADJ$lo[i])),
    hi_adj = HADJ$hi_adj[i], hi_adj2 = HADJ$hi_adj2[i],
    kappa = kb$kappa, cov_err = kb$cov_err, cor_err = kb$cor_err, var_ref = kb$var_ref,
    thr_k0_g11 = 1 / 1.1, thr_kap_g11 = (1 - kb$kappa) / 1.1,
    thr_k0_g12 = 1 / 1.2, thr_kap_g12 = (1 - kb$kappa) / 1.2,
    thr_k0_g13 = 1 / 1.3, thr_kap_g13 = (1 - kb$kappa) / 1.3
  )
}
DT108 <- rbindlist(rows_108)
fwrite(DT108, file.path(OUT_DIR, "stratum_kappa_108.tsv"), sep = "\t")

## Summarize reversal counts across gamma under kappa = 0 vs measured per-stratum kappa
gammas <- c(1.1, 1.2, 1.3, 1.5, 2.0)
cnt_rows <- list()
for (gm in gammas) {
  t0 <- 1 / gm
  tk <- (1 - DT108$kappa) / gm
  cnt_rows[[length(cnt_rows) + 1L]] <- data.table(
    gamma = gm,
    thr_kappa0 = round(t0, 4),
    median_thr_kappa = round(median(tk), 4),
    iqr_thr_kappa_lo = round(quantile(tk, 0.25), 4),
    iqr_thr_kappa_hi = round(quantile(tk, 0.75), 4),
    pt_below_k0 = sum(DT108$h < t0),
    pt_below_kap = sum(DT108$h < tk),
    ci_unwidened_below_k0 = sum(DT108$hi < t0),
    ci_unwidened_below_kap = sum(DT108$hi < tk),
    ci_rho_below_k0 = sum(DT108$hi_adj < t0),
    ci_rho_below_kap = sum(DT108$hi_adj < tk),
    ci_rho2_below_k0 = sum(DT108$hi_adj2 < t0),
    ci_rho2_below_kap = sum(DT108$hi_adj2 < tk),
    ci_rho2_span_k0 = sum(DT108$lo_adj2 <= t0 & DT108$hi_adj2 >= t0),
    ci_rho2_span_kap = sum(DT108$lo_adj2 <= tk & DT108$hi_adj2 >= tk),
    ci_rho2_above_k0 = sum(DT108$lo_adj2 > t0),
    ci_rho2_above_kap = sum(DT108$lo_adj2 > tk)
  )
}
CNT <- rbindlist(cnt_rows)
## Verify exact match at gamma = 1.1 with manuscript text (2 below, 96 span, 10 above; 61 point estimates)
stopifnot(
  CNT[gamma == 1.1, pt_below_k0] == 61L,
  CNT[gamma == 1.1, ci_rho2_below_k0] == 2L,
  CNT[gamma == 1.1, ci_rho2_span_k0] == 96L,
  CNT[gamma == 1.1, ci_rho2_above_k0] == 10L
)
fwrite(CNT, file.path(OUT_DIR, "stratum_kappa_reversal_counts.tsv"), sep = "\t")

cat("=== Per-stratum-timepoint kappa distribution across 108 cells ===\n")
cat(sprintf("kappa: min=%.4f, Q25=%.4f, median=%.4f, Q75=%.4f, max=%.4f, positive=%d/108\n",
            min(DT108$kappa), quantile(DT108$kappa, 0.25), median(DT108$kappa),
            quantile(DT108$kappa, 0.75), max(DT108$kappa), sum(DT108$kappa > 0)))
cat(sprintf("cor_err: min=%.4f, median=%.4f, max=%.4f\n",
            min(DT108$cor_err), median(DT108$cor_err), max(DT108$cor_err)))
cat("\n=== Reversal counts: kappa = 0 vs measured per-stratum kappa ===\n")
print(CNT)
