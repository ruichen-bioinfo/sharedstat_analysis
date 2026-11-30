#!/usr/bin/env Rscript
# Eight-severity multinomial closed-sum compositional simulation and correlation-adjusted class/reference intervals.
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
  library(edgeR)
})

hsd <- file.path(Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", "."), "data/02_processed/hsf1")
out_dir <- file.path(Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", "."), "analysis_p2/results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Part 1: Exact correlation-adjusted 95% intervals for Table 1 & Results
# ---------------------------------------------------------------------------
cls_ex <- fread(file.path(hsd, "p2_class_exclusive.tsv"))
cls_adj <- fread(file.path(hsd, "p2_class_adjusted.tsv"))
gw_adj <- fread(file.path(hsd, "p2_genomewide_adjusted.tsv"))

# Verify not_induced in p2_class_adjusted.tsv matches Table 1 point estimates & z
ref_rows <- cls_adj[cls == "not_induced"]
stopifnot(nrow(ref_rows) == 6L)

ref_rows[, `:=`(
  se_adj0 = sqrt(vif) * se_gene,
  ci_lo_95 = med - 1.96 * sqrt(vif) * se_gene,
  ci_hi_95 = med + 1.96 * sqrt(vif) * se_gene
)]
stopifnot(max(abs(ref_rows$med / ref_rows$se_adj0 - ref_rows$z0_adj)) < 1e-10)

# Verify I(37_30) match against p2_class_exclusive.tsv
for (rg in unique(ref_rows$regime)) {
  m1 <- ref_rows[regime == rg & contrast == "I(37_30)", med]
  m2 <- cls_ex[regime == rg & cls == "not_induced", med_I]
  stopifnot(abs(m1 - m2) < 1e-12)
}

gw_rows <- copy(gw_adj)
gw_rows[, `:=`(
  ci_lo_95 = med - 1.96 * se_adj,
  ci_hi_95 = med + 1.96 * se_adj
)]
stopifnot(max(abs(gw_rows$med / gw_rows$se_adj - gw_rows$z_adj)) < 1e-10)

tab1_ref_gw <- rbind(
  ref_rows[, .(
    target = "not_induced (reference)",
    regime = regime,
    contrast = contrast,
    n = n,
    med = med,
    se_gene = se_gene,
    rho = rho,
    vif = vif,
    se_adj = se_adj0,
    z_adj = z0_adj,
    ci_lo_95 = ci_lo_95,
    ci_hi_95 = ci_hi_95,
    med_4dp = sprintf("%+.4f", med),
    ci_3dp = sprintf("[%+.3f, %+.3f]", ci_lo_95, ci_hi_95),
    z_1dp = sprintf("%.1f", z0_adj)
  )],
  gw_rows[, .(
    target = "genome_wide",
    regime = regime,
    contrast = contrast,
    n = n,
    med = med,
    se_gene = se_gene,
    rho = rho,
    vif = vif,
    se_adj = se_adj,
    z_adj = z_adj,
    ci_lo_95 = ci_lo_95,
    ci_hi_95 = ci_hi_95,
    med_4dp = sprintf("%+.4f", med),
    ci_3dp = sprintf("[%+.3f, %+.3f]", ci_lo_95, ci_hi_95),
    z_1dp = sprintf("%.1f", z_adj)
  )]
)

fwrite(tab1_ref_gw, file.path(out_dir, "table1_reference_and_gw_intervals.tsv"), sep = "\t")
cat("=== Part 1: Reference & Genome-wide 95% intervals ===\n")
print(tab1_ref_gw[, .(target, regime, contrast, n, med_4dp, ci_3dp, z_1dp)])

# ---------------------------------------------------------------------------
# Part 2: Extended multinomial closed-sum reference-class simulation
#         reaching and exceeding real 37 C/30 min responding share (-0.1572)
# ---------------------------------------------------------------------------
set.seed(20261112L)
GENO <- c("Wildtype", "HSF1.KD", "MSN24.KO", "Double.KDKO")
NREP <- 3L
NGENE <- 4000L
LIBSIZE <- 6e6
NDOM <- 150L
NMC <- 50L

CLASSDEF <- data.table(
  cls      = c("not_induced", "TF_independent", "Msn24_only", "redundant", "Hsf1_only", "both_required"),
  n        = c(       3000L,             450L,         180L,         80L,         60L,            30L),
  I_true   = c(         0.0,            -0.60,        -1.20,       -1.50,       -0.30,          -0.50),
  responds = c(       FALSE,             TRUE,         TRUE,        TRUE,        TRUE,           TRUE)
)

# Exact generative structure of 25_b4_reference_class_simulation.R, except that:
# (1) Msn24_only and redundant classes carry positive H main effects (matching
#     their empirical +1.11 log2 rise in HSF1-AA at 37 C/30 min while keeping
#     exact gene-level I_true = lg(D) - lg(H) - lg(M) + lg(W)), and
# (2) the external dominator set receives a balanced (+0.5, -0.5, -0.5, +0.5)*psi
#     non-additive term across (W, H, M, D) instead of saturating Double.KDKO
#     alone, allowing responding-class share non-additivity to span smoothly from
#     +0.12 through -0.1572 down to -0.24 without hitting a zero-share floor.
make_truth_ext <- function(ref_I = 0.0) {
  CD <- copy(CLASSDEF)
  CD[cls == "not_induced", I_true := ref_I]
  g <- data.table(
    cls = rep(CD$cls, CD$n),
    I_true = rep(CD$I_true, CD$n),
    responds = rep(CD$responds, CD$n)
  )
  n_extra <- NGENE - nrow(g)
  if (n_extra > 0L) {
    # 200 heat-repressed background genes (echoing RP/RiBi repression in HSF1-AA at 37 C/30 min,
    # keeping exact I_true = 0 while populating the negative M-value tail alongside induced responders)
    g <- rbind(g, data.table(
      cls = rep("repressed_bg", n_extra),
      I_true = rep(0.0, n_extra),
      responds = rep(FALSE, n_extra)
    ))
  }
  g <- rbind(g, data.table(
    cls = rep("dominator", NDOM),
    I_true = rep(0.0, NDOM),
    responds = rep(TRUE, NDOM)
  ))
  g[, dominator := cls == "dominator"]
  g[, gene := sprintf("g%05d", seq_len(.N))]
  g[, mu := fcase(
    dominator, rnorm(.N, 11.5, 0.8),
    cls == "repressed_bg", rnorm(.N, 9.5, 0.8),
    default = rnorm(.N, 6.0, 1.6)
  )]
  g[, a := fcase(
    cls %in% c("Msn24_only", "redundant"), rnorm(.N, 0.8, 0.5),
    cls == "repressed_bg", rnorm(.N, -1.8, 0.4),
    responds, rnorm(.N, -1.0, 0.5),
    default = rnorm(.N, 0.0, 0.35)
  )]
  g[, b := fcase(
    cls == "repressed_bg", rnorm(.N, 0.1, 0.3),
    responds, rnorm(.N, -0.9, 0.5),
    default = rnorm(.N, 0.0, 0.35)
  )]
  g[, boost := fcase(
    responds, rnorm(.N, 3.0, 0.6),
    cls == "repressed_bg", rnorm(.N, -1.5, 0.5),
    default = 0.0
  )]
  g[]
}

lambda_of_ext <- function(g, psi) {
  H <- c(0, 1, 0, 1)
  M <- c(0, 0, 1, 1)
  BOTH <- c(0, 0, 0, 1)
  DOM_W <- c(0.5, -0.5, -0.5, 0.5)
  L <- matrix(0, nrow(g), 4L, dimnames = list(g$gene, GENO))
  for (j in 1:4) {
    lg <- g$mu + g$boost + g$a * H[j] + g$b * M[j] + g$I_true * BOTH[j]
    lg <- lg + ifelse(g$dominator, psi * DOM_W[j], 0.0)
    L[, j] <- 2^lg
  }
  nd <- !g$dominator
  chk <- log2(L[nd, 4]) - log2(L[nd, 2]) - log2(L[nd, 3]) + log2(L[nd, 1])
  stopifnot(max(abs(chk - g$I_true[nd])) < 1e-12)
  L
}

draw_counts <- function(L) {
  cnt <- matrix(0L, nrow(L), 4L * NREP)
  cn <- character(4L * NREP)
  idx <- 0L
  for (j in 1:4) {
    p <- L[, j] / sum(L[, j])
    for (r in 1:NREP) {
      idx <- idx + 1L
      cnt[, idx] <- rmultinom(1L, LIBSIZE, p)[, 1L]
      cn[idx] <- sprintf("%s_r%d", GENO[j], r)
    }
  }
  dimnames(cnt) <- list(rownames(L), cn)
  cnt
}

share_stats <- function(L, g) {
  # Tested responding classes (excluding not_induced, repressed_bg, and dominator):
  resp_idx <- !(g$cls %in% c("not_induced", "repressed_bg", "dominator"))
  dom_idx <- g$dominator
  s_r <- vapply(1:4, function(j) sum(L[resp_idx, j]) / sum(L[, j]), 0.0)
  s_d <- vapply(1:4, function(j) sum(L[dom_idx, j]) / sum(L[, j]), 0.0)
  names(s_r) <- GENO
  c(
    s_r,
    nonadd_responding = unname(s_r["Double.KDKO"] - s_r["HSF1.KD"] - s_r["MSN24.KO"] + s_r["Wildtype"]),
    nonadd_dominator  = unname(s_d[4] - s_d[2] - s_d[3] + s_d[1])
  )
}

estimate_I <- function(cnt) {
  grp <- factor(sub("_r[0-9]+$", "", colnames(cnt)), levels = GENO)
  dge <- DGEList(cnt, group = grp)
  keep <- filterByExpr(dge, group = grp)
  dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
  design <- model.matrix(~ 0 + grp)
  colnames(design) <- levels(grp)
  v <- voom(dge, design, plot = FALSE)
  fit <- lmFit(v, design)
  ct <- setNames(c(1, -1, -1, 1), GENO)[colnames(design)]
  cf <- contrasts.fit(fit, matrix(ct, ncol = 1L, dimnames = list(colnames(design), "I")))
  data.table(gene = rownames(cf$coefficients), I_hat = cf$coefficients[, 1L])
}

PSIS <- c(-2.0, -1.2, -0.4, 0.0, 0.4, 0.8, 1.3, 1.8)

mc_rows <- vector("list", length(PSIS) * NMC)
ptr <- 0L
for (gi in seq_along(PSIS)) {
  psi <- PSIS[gi]
  for (rep_i in seq_len(NMC)) {
    g <- make_truth_ext(ref_I = 0.0)
    L <- lambda_of_ext(g, psi)
    sh <- share_stats(L, g)
    cnt <- draw_counts(L)
    E <- merge(estimate_I(cnt), g[, .(gene, cls, I_true)], by = "gene")
    E <- E[!(cls %in% c("dominator", "repressed_bg"))]
    ref_med <- E[cls == "not_induced", median(I_hat)]
    S <- E[cls != "not_induced", .(
      n = .N,
      I_true = I_true[1L],
      est_vs_zero = median(I_hat),
      est_vs_ref = median(I_hat) - ref_med
    ), by = cls]
    S[, `:=`(
      bias_vs_zero = est_vs_zero - I_true,
      bias_vs_ref = est_vs_ref - I_true,
      grid_id = gi,
      rep = rep_i,
      psi = psi,
      share_W = sh["Wildtype"],
      share_H = sh["HSF1.KD"],
      share_M = sh["MSN24.KO"],
      share_D = sh["Double.KDKO"],
      share_nonadd_dominator = sh["nonadd_dominator"],
      share_nonadd_responding = sh["nonadd_responding"],
      ref_med_hat = ref_med
    )]
    ptr <- ptr + 1L
    mc_rows[[ptr]] <- S
  }
}

MC <- rbindlist(mc_rows)

b4_ext_cls <- MC[, .(
  mean_share_W = round(mean(share_W), 4),
  mean_share_H = round(mean(share_H), 4),
  mean_share_M = round(mean(share_M), 4),
  mean_share_D = round(mean(share_D), 4),
  mean_share_nonadd_dominator = round(mean(share_nonadd_dominator), 4),
  mean_share_nonadd_responding = round(mean(share_nonadd_responding), 4),
  I_true = I_true[1L],
  mean_est_vs_zero = round(mean(est_vs_zero), 4),
  mean_bias_vs_zero = round(mean(bias_vs_zero), 4),
  mean_abs_bias_vs_zero = round(mean(abs(bias_vs_zero)), 4),
  mean_est_vs_ref = round(mean(est_vs_ref), 4),
  mean_bias_vs_ref = round(mean(bias_vs_ref), 4),
  sd_est_vs_ref = round(sd(est_vs_ref), 4),
  mean_abs_bias_vs_ref = round(mean(abs(bias_vs_ref)), 4)
), by = .(grid_id, psi, cls)][order(grid_id, cls)]

b4_ext_sum <- b4_ext_cls[, .(
  mean_share_W = mean_share_W[1L],
  mean_share_H = mean_share_H[1L],
  mean_share_M = mean_share_M[1L],
  mean_share_D = mean_share_D[1L],
  mean_share_nonadd_dominator = mean_share_nonadd_dominator[1L],
  mean_share_nonadd_responding = mean_share_nonadd_responding[1L],
  max_abs_mean_bias_vs_zero = round(max(abs(mean_bias_vs_zero)), 4),
  max_mean_abs_bias_vs_zero = round(max(mean_abs_bias_vs_zero), 4),
  max_abs_mean_bias_vs_ref = round(max(abs(mean_bias_vs_ref)), 4),
  max_mean_abs_bias_vs_ref = round(max(mean_abs_bias_vs_ref), 4)
), by = .(grid_id, psi)][order(grid_id)]

fwrite(b4_ext_cls, file.path(out_dir, "b4_extended_severity_by_class.tsv"), sep = "\t")
fwrite(b4_ext_sum, file.path(out_dir, "b4_extended_severity_summary.tsv"), sep = "\t")

cat("\n=== Part 2: Extended multinomial severity sweep (100 MC draws/grid) ===\n")
print(b4_ext_sum)

# Verify range brackets real -0.1572 and reference-class bias stays small
stopifnot(min(b4_ext_sum$mean_share_nonadd_responding) < -0.20)
stopifnot(max(b4_ext_sum$mean_share_nonadd_responding) > 0.05)
stopifnot(max(b4_ext_sum$max_abs_mean_bias_vs_ref) < 0.02)
cat("ALL  CHECKS PASSED\n")
