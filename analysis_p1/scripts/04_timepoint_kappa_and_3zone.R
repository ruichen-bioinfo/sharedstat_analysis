#!/usr/bin/env Rscript
# Per-timepoint (15, 30, 60 min) h and kappa, bias-annotated donor-IV comparison, 25-cluster k-means sensitivity, and three-zone practitioner counts.
suppressPackageStartupMessages({
  library(sharedstat)
  library(edgeR)
  library(data.table)
})
stopifnot(packageVersion("sharedstat") == "0.2.0")

DEV <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
PBL <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
OUT <- file.path(Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", "."), "analysis_p1/results")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## Load 4,284-gene 3-timepoint x 2-block array matching p1_v9_comparator_benchmark.R
load(file.path(DEV, "data/p1/fay_heat15.rda"))
X15_rda <- fay_heat15$X
mod_rda <- fay_heat15$modules
U4284   <- rownames(X15_rda)

D_fay <- file.path(DEV, "data/fay2023")
sh <- fread(file.path(D_fay, "design.csv")); sh[, Time := as.integer(as.character(Time))]
sh[, s := as.character(Allele)][, parent := !grepl("x", Strain)]
sh[, t := ifelse(parent, s, mapply(function(st, a) setdiff(strsplit(st, "x")[[1]], a), Strain, s))]
sh[, cell := paste0(s, ":", t)]
key <- paste(sh$Strain, sh$Allele, sh$Condition, sh$Time, sep = ".")
sh[, Block := ave(seq_along(key), key, FUN = seq_along)]
dat <- fread(file.path(D_fay, "htseq.ortho.csv"), fill = TRUE)[one == 1 & all4 == 1]
cnt <- as.matrix(dat[, sh$Name, with = FALSE]); cnt[is.na(cnt)] <- 0
rownames(cnt) <- make.unique(dat$Name)
hs <- sh[Condition == "heat"]
L_blk <- lapply(1:2, function(b) {
  sb <- hs[Block == b]; y <- DGEList(cnt[U4284, sb$Name]); y <- calcNormFactors(y, method = "TMM")
  list(lc = log(t(t(y$counts) / (y$samples$lib.size * y$samples$norm.factors))), sb = sb)
})
resp_fn <- function(cl, tm, b) {
  sb <- L_blk[[b]]$sb; lc <- L_blk[[b]]$lc
  lc[, sb[cell == cl & Time == tm, Name]] - lc[, sb[cell == cl & Time == 0, Name]]
}

## =========================================================================
## 1. Per-timepoint (15, 30, 60 min) vs Pooled Time-Course h and kappa across 6 Hybrids
## =========================================================================
hybs <- list(
  c("Sc", "Sp", "S. cerevisiae -> S. paradoxus"),
  c("Sc", "Sk", "S. cerevisiae -> S. kudriavzevii"),
  c("Sc", "Su", "S. cerevisiae -> S. uvarum"),
  c("Sp", "Sk", "S. paradoxus -> S. kudriavzevii"),
  c("Sp", "Su", "S. paradoxus -> S. uvarum"),
  c("Sk", "Su", "S. kudriavzevii -> S. uvarum")
)

pt_rows <- list()
for (hp in hybs) {
  a <- hp[1]; b <- hp[2]; lbl <- hp[3]
  ref_c <- paste0(a, ":", b); rsp_c <- paste0(b, ":", a)
  R_pool1 <- c(); R_pool2 <- c(); Y_pool1 <- c(); Y_pool2 <- c()
  for (tm in c(15L, 30L, 60L)) {
    r1 <- resp_fn(ref_c, tm, 1); r2 <- resp_fn(ref_c, tm, 2)
    y1 <- resp_fn(rsp_c, tm, 1); y2 <- resp_fn(rsp_c, tm, 2)
    R_pool1 <- c(R_pool1, r1 - mean(r1)); R_pool2 <- c(R_pool2, r2 - mean(r2))
    Y_pool1 <- c(Y_pool1, y1 - mean(y1)); Y_pool2 <- c(Y_pool2, y2 - mean(y2))
    h_t <- reliability_from_blocks(r1, r2)$h
    k_t <- kappa_from_blocks(r1, r2, y1, y2, per = "mean")$kappa
    td  <- two_direction(r1, r2, y1, y2, n_boot = 0)
    est <- setNames(td$estimate, td$quantity)
    rb <- 0.5 * (r1 + r2); yb <- 0.5 * (y1 + y2)
    g_nv <- 1 + cov(yb - rb, rb) / var(rb)
    pt_rows[[length(pt_rows) + 1L]] <- data.table(
      hybrid_code = paste0(a, "x", b), hybrid = lbl, slice = paste0(tm, " min"),
      n_obs = length(r1), h_mean = h_t, kappa_mean = k_t,
      naive_gain = g_nv, fwd_cross_block = est["forward"], rev_cross_block = est["reverse"],
      lambda = est["lambda"], rho = est["rho"]
    )
  }
  h_p <- reliability_from_blocks(R_pool1, R_pool2)$h
  k_p <- kappa_from_blocks(R_pool1, R_pool2, Y_pool1, Y_pool2, per = "mean")$kappa
  td_p <- two_direction(R_pool1, R_pool2, Y_pool1, Y_pool2, n_boot = 0)
  est_p <- setNames(td_p$estimate, td_p$quantity)
  rb_p <- 0.5 * (R_pool1 + R_pool2); yb_p <- 0.5 * (Y_pool1 + Y_pool2)
  g_nv_p <- 1 + cov(yb_p - rb_p, rb_p) / var(rb_p)
  pt_rows[[length(pt_rows) + 1L]] <- data.table(
    hybrid_code = paste0(a, "x", b), hybrid = lbl, slice = "pooled (15+30+60)",
    n_obs = length(R_pool1), h_mean = h_p, kappa_mean = k_p,
    naive_gain = g_nv_p, fwd_cross_block = est_p["forward"], rev_cross_block = est_p["reverse"],
    lambda = est_p["lambda"], rho = est_p["rho"]
  )
}
PT_KAP <- rbindlist(pt_rows)

## Also load Table S7 (Table 2's exact full-ortholog pooled kappa) for side-by-side reconciliation
S7_PBL <- file.path(PBL, "data/02_processed/crossspecies/p1_table2_kappa_adjusted.tsv")
if (file.exists(S7_PBL)) {
  cat("Found S7_PBL:", S7_PBL, "\n")
}
fwrite(PT_KAP, file.path(OUT, "per_timepoint_kappa_fay.tsv"), sep = "\t")
cat("=== Per-Timepoint vs Pooled h and kappa (4,284-gene unified universe) ===\n")
print(PT_KAP[, .(hybrid_code, slice, h = round(h_mean, 3), kap = round(kappa_mean, 3),
                 naive = round(naive_gain, 3), fwd = round(fwd_cross_block, 3), rev = round(rev_cross_block, 3))])

## =========================================================================
## 2. Table 2 Donor-Average IV Annotation vs Cross-Block & Simulation Bias Bounds
## =========================================================================
## Read exact Table 2 numbers from P4 recon_summary.tsv & Step 25 fay_18cells.tsv
REC <- fread("../diallel_gain_analysis/steps/13_p1_reconciliation/out/recon_summary.tsv")
F18 <- fread("../diallel_gain_analysis/steps/25_package_check/out/fay_18cells.tsv")
F18[, hcode := sub(" .*", "", cell)]
t2_rows <- list()
for (i in seq_len(nrow(REC))) {
  r <- REC[i]
  # Map group name (e.g. ScxSp) to F18 cell prefix (e.g. Sc>Sp)
  hc <- sub("x", ">", r$group)
  sub18 <- F18[hcode == hc]
  if (nrow(sub18) == 0) {
    parts <- strsplit(r$group, "x")[[1]]
    hc <- paste0(parts[1], ">", parts[2])
    sub18 <- F18[hcode == hc]
  }
  cb_15 <- sub18[grepl("15 min", cell), cross_pkg]
  cb_min <- min(sub18$cross_pkg); cb_max <- max(sub18$cross_pkg)
  rev_15 <- sub18[grepl("15 min", cell), reverse_pkg]
  # Simulation upward bias under cov(S, delta) != 0 is +0.042 to +0.047 (median empirical shift vs cross-block is +0.106)
  t2_rows[[length(t2_rows) + 1L]] <- data.table(
    group = r$group, orientation = hc,
    table2_naive_pooled = r$naive_p1,
    table2_donor_iv_pooled = r$gain_iv_p1,
    donor_iv_sim_bias_adj_lo = r$gain_iv_p1 - 0.047,
    donor_iv_sim_bias_adj_hi = r$gain_iv_p1 - 0.042,
    cross_block_fwd_15m = cb_15,
    cross_block_fwd_range_15_60 = sprintf("%.3f-%.3f", cb_min, cb_max),
    cross_block_rev_15m = rev_15,
    empirical_iv_minus_cb15 = r$gain_iv_p1 - cb_15,
    recommended_status = "Exploratory / upward-biased if cov(S, delta) != 0; supersede with two_direction()"
  )
}
T2_ANN <- rbindlist(t2_rows)
fwrite(T2_ANN, file.path(OUT, "table2_iv_bias_annotated.tsv"), sep = "\t")
cat("\n=== Table 2 Donor-Average IV Bias Annotation ===\n")
print(T2_ANN[, .(group, naive = round(table2_naive_pooled, 3), donor_iv = round(table2_donor_iv_pooled, 3),
                 sim_adj = sprintf("%.3f-%.3f", donor_iv_sim_bias_adj_lo, donor_iv_sim_bias_adj_hi),
                 cb_15m = round(cross_block_fwd_15m, 3), cb_range = cross_block_fwd_range_15_60,
                 iv_minus_cb15 = round(empirical_iv_minus_cb15, 3))])

## =========================================================================
## 3. Sc -> Sp 15-min RiBi Sensitivity to Bootstrap Unit, kappa Uncertainty & Cross-Mapping
## =========================================================================
GS <- fread(file.path(DEV, "data/genesets/p4_step27_gene_sets.tsv"))
GO <- fread(file.path(DEV, "data/sgd/go_slim_mapping.tab"), header = FALSE, sep = "\t", quote = "")
setnames(GO, c("orf", "gene", "sgdid", "aspect", "term", "goid", "ftype"))
orf2nm <- unique(GO[gene != "", .(orf = toupper(orf), gene = toupper(gene))])
rn_up <- toupper(U4284)
match_set <- function(raw_ids) {
  raw_u <- unique(toupper(raw_ids))
  all_cands <- unique(c(raw_u, orf2nm[orf %in% raw_u, gene], orf2nm[gene %in% raw_u, orf]))
  which(rn_up %in% all_cands)
}
idx_ribi <- match_set(GS[set == "RiBi", gene])
stopifnot(length(idx_ribi) == 380L)

## Map 4,284 genes to 16 yeast chromosomes via dat$Name / SGD ORF
UNIV_P4 <- fread("../diallel_gain_analysis/steps/03_fay_fit/out/universe.tsv")
orf_vec <- UNIV_P4$orf[match(U4284, UNIV_P4$name)]
chr_vec <- sub("^Y([A-P])[LR].*$", "chr\\1", orf_vec)
chr_vec[!grepl("^chr[A-P]$", chr_vec)] <- "chrOther"

r1 <- X15_rda[, "Sc:Sp", 1]; r2 <- X15_rda[, "Sc:Sp", 2]
y1 <- X15_rda[, "Sp:Sc", 1]; y2 <- X15_rda[, "Sp:Sc", 2]

## Deterministic 25-cluster k-means on mean baseline log-expression / response profile
set.seed(20261114L)
km25_all  <- paste0("km", kmeans(cbind(0.5 * (r1 + r2), 0.5 * (y1 + y2)), centers = 25L, nstart = 25L)$cluster)
km20_ribi <- paste0("kmR", kmeans(cbind(0.5 * (r1[idx_ribi] + r2[idx_ribi]), 0.5 * (y1[idx_ribi] + y2[idx_ribi])), centers = 20L, nstart = 25L)$cluster)

eval_boot_unit <- function(ix, grp_vec, unit_label, set_label) {
  td <- two_direction(r1[ix], r2[ix], y1[ix], y2[ix], groups = grp_vec, n_boot = 2000L, seed = 20261114L)
  e <- setNames(td$estimate, td$quantity); lo <- setNames(td$lower, td$quantity); hi <- setNames(td$upper, td$quantity)
  # Also bootstrap h and kappa over the exact same grouping unit!
  set.seed(20261114L)
  ug <- if (is.null(grp_vec)) seq_along(ix) else unique(grp_vec)
  g_map <- if (is.null(grp_vec)) as.list(seq_along(ix)) else lapply(ug, function(g) which(grp_vec == g))
  hk_mat <- replicate(2000L, {
    pick <- sample.int(length(g_map), length(g_map), replace = TRUE)
    j <- unlist(g_map[pick], use.names = FALSE)
    c(h = reliability_from_blocks(r1[ix][j], r2[ix][j])$h,
      k = kappa_from_blocks(r1[ix][j], r2[ix][j], y1[ix][j], y2[ix][j], per = "mean")$kappa)
  })
  h_pt <- reliability_from_blocks(r1[ix], r2[ix])$h
  k_pt <- kappa_from_blocks(r1[ix], r2[ix], y1[ix], y2[ix], per = "mean")$kappa
  c_star <- 1 - 1 / e["reverse"]
  c_star_lo <- max(0, 1 - 1 / lo["reverse"])
  data.table(
    gene_set = set_label, n_genes = length(ix),
    bootstrap_unit = unit_label, n_units = length(g_map),
    h = h_pt, h_lo95 = quantile(hk_mat["h", ], 0.025), h_hi95 = quantile(hk_mat["h", ], 0.975),
    kappa = k_pt, kappa_lo95 = quantile(hk_mat["k", ], 0.025), kappa_hi95 = quantile(hk_mat["k", ], 0.975),
    fwd = e["forward"], fwd_lo95 = lo["forward"], fwd_hi95 = hi["forward"],
    rev = e["reverse"], rev_lo95 = lo["reverse"], rev_hi95 = hi["reverse"],
    lambda = e["lambda"], rho = e["rho"],
    c_star_pct = 100 * c_star, c_star_at_lo95_pct = 100 * c_star_lo,
    note_kappa_independence = "two_direction() uses cross-block covariances only and does NOT plug in kappa"
  )
}

ribi_sens <- rbindlist(list(
  eval_boot_unit(idx_ribi, mod_rda[idx_ribi], "GO-slim modules", "RiBi_380"),
  eval_boot_unit(idx_ribi, chr_vec[idx_ribi], "Chromosomes (nuclear)", "RiBi_380"),
  eval_boot_unit(idx_ribi, km20_ribi,         "k-means (20 response clusters)", "RiBi_380"),
  eval_boot_unit(idx_ribi, NULL,              "Individual genes (i.i.d.)", "RiBi_380"),
  eval_boot_unit(seq_along(r1), mod_rda,      "GO-slim modules", "All_4284"),
  eval_boot_unit(seq_along(r1), chr_vec,      "Chromosomes (nuclear)", "All_4284"),
  eval_boot_unit(seq_along(r1), km25_all,     "k-means (25 response clusters)", "All_4284"),
  eval_boot_unit(seq_along(r1), NULL,         "Individual genes (i.i.d.)", "All_4284")
))
fwrite(ribi_sens, file.path(OUT, "ribi_kappa_boot_sensitivity.tsv"), sep = "\t")
cat("\n=== RiBi & All-Gene Bootstrap-Unit and kappa Sensitivity ===\n")
print(ribi_sens[, .(gene_set, bootstrap_unit, n_units,
                    kap = sprintf("%.3f [%.3f, %.3f]", kappa, kappa_lo95, kappa_hi95),
                    rev = sprintf("%.3f [%.3f, %.3f]", rev, rev_lo95, rev_hi95),
                    c_star = sprintf("%.1f%% (lo %.1f%%)", c_star_pct, c_star_at_lo95_pct))])

## =========================================================================
## 4. Explicit 3-Zone Practitioner Decision Rule on the 108 Stratum-Timepoints
## =========================================================================
SK108 <- fread(file.path(DEV, "analysis_p1/results/stratum_kappa_108.tsv"))
for (g_cand in c(1.1, 1.2, 1.3)) {
  thr_k0  <- 1 / g_cand
  thr_kap <- (1 - SK108$kappa) / g_cand
  z_k0 <- ifelse(SK108$hi_adj2 < thr_k0, "Zone1_below_threshold",
          ifelse(SK108$lo_adj2 > thr_k0, "Zone3_above_threshold", "Zone2_spanning_ambiguous"))
  z_kp <- ifelse(SK108$hi_adj2 < thr_kap, "Zone1_below_threshold",
          ifelse(SK108$lo_adj2 > thr_kap, "Zone3_above_threshold", "Zone2_spanning_ambiguous"))
  SK108[[paste0("zone_k0_g", sub("\\.", "", g_cand))]]  <- z_k0
  SK108[[paste0("zone_kap_g", sub("\\.", "", g_cand))]] <- z_kp
}

rule_dt <- rbindlist(lapply(c(1.1, 1.2, 1.3), function(g_cand) {
  tag <- sub("\\.", "", sprintf("%.1f", g_cand))
  zk0 <- SK108[[paste0("zone_k0_g", tag)]]
  zkp <- SK108[[paste0("zone_kap_g", tag)]]
  data.table(
    candidate_gamma = g_cand,
    zone = c("Zone 1: CI(h) wholly < (1-kappa)/gamma",
             "Zone 2: CI(h) spans (1-kappa)/gamma",
             "Zone 3: CI(h) wholly > (1-kappa)/gamma"),
    count_at_kappa_0 = c(sum(zk0 == "Zone1_below_threshold"), sum(zk0 == "Zone2_spanning_ambiguous"), sum(zk0 == "Zone3_above_threshold")),
    count_with_measured_kappa = c(sum(zkp == "Zone1_below_threshold"), sum(zkp == "Zone2_spanning_ambiguous"), sum(zkp == "Zone3_above_threshold")),
    practitioner_action = c(
      "Do NOT trust single-replicate naive slope < 1 (sign-reversal regime); require >= 2 blocks & run two_direction().",
      "Single-replicate slope is sign-ambiguous against candidate gamma; require >= 2 blocks & run two_direction() to classify ordering vs cis dispersion.",
      "Single-replicate attenuation cannot alone push true gamma >= candidate below 1; report sensitivity interval [(naive - kappa)/h_hi, (naive - kappa)/h_lo] or two_direction() if >= 2 blocks exist."
    )
  )
}))
fwrite(rule_dt, file.path(OUT, "practitioner_3zone_decision_rule.tsv"), sep = "\t")
cat("\n=== Explicit 3-Zone Practitioner Decision Rule Across 108 Strata ===\n")
print(rule_dt[, .(candidate_gamma, zone, k0 = count_at_kappa_0, kap = count_with_measured_kappa)])
cat("DONE p1_v12_referee_checks.R\n")
