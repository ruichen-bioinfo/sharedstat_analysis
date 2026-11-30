#!/usr/bin/env Rscript
# Head-to-head benchmark of eight gain estimators in simulation and on the six 15-min Fay hybrids, plus runtime and Keyport Kik reconciliation.
suppressPackageStartupMessages({
  library(sharedstat)
  library(limma)
  library(edgeR)
  library(data.table)
})
stopifnot(packageVersion("sharedstat") == "0.2.0")

DEV <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
PBL <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
out_dir <- file.path(Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", "."), "analysis_p1/results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## --- Method implementations ---
fit_simex <- function(x, y, sigma2_u, lambdas = c(0, 0.5, 1.0, 1.5, 2.0), B = 100L) {
  n <- length(x)
  su <- sqrt(max(sigma2_u, 0))
  if (su < 1e-12) return(unname(cov(x, y) / var(x)))
  b_lam <- vapply(lambdas, function(lam) {
    if (lam == 0) return(unname(cov(x, y) / var(x)))
    sl <- replicate(B, {
      xb <- x + sqrt(lam) * su * rnorm(n)
      cov(xb, y) / var(xb)
    })
    mean(sl)
  }, numeric(1))
  cf <- coef(lm(b_lam ~ lambdas + I(lambdas^2)))
  unname(cf[1] - cf[2] + cf[3])
}

fit_deming <- function(x, y, s2_ux, s2_uy) {
  delta <- if (s2_ux > 1e-12) s2_uy / s2_ux else 1.0
  sxx <- var(x); syy <- var(y); sxy <- cov(x, y)
  num <- (syy - delta * sxx) + sqrt((syy - delta * sxx)^2 + 4 * delta * sxy^2)
  unname(num / (2 * sxy))
}

fit_limma_dupcor_panel <- function(M_6col) {
  ## Standard Bioconductor limma::duplicateCorrelation across 3 timepoints x 2 replicate blocks
  des <- model.matrix(~ factor(c(15, 30, 60, 15, 30, 60)))
  dc <- duplicateCorrelation(M_6col, design = des, block = c(1, 1, 1, 2, 2, 2))
  r_cons <- max(min(dc$consensus.correlation, 0.999), 0.01)
  list(r_cons = r_cons, h_sb = 2 * r_cons / (1 + r_cons))
}

run_2block_comparators <- function(r1, r2, y1, y2, h_dupcor_sb = NA_real_, simex_B = 80L) {
  rbar <- 0.5 * (r1 + r2)
  ybar <- 0.5 * (y1 + y2)
  dbar <- ybar - rbar
  s2_ur <- 0.25 * var(r1 - r2)
  s2_uy <- 0.25 * var(y1 - y2)

  h_ss <- reliability_from_blocks(r1, r2)$h
  k_ss <- kappa_from_blocks(r1, r2, y1, y2, per = "mean")$kappa

  g_naive   <- 1 + cov(dbar, rbar) / var(rbar)
  g_regcal  <- g_naive / h_ss
  g_dupcor  <- if (!is.na(h_dupcor_sb)) g_naive / h_dupcor_sb else NA_real_
  g_simex_D <- 1 + fit_simex(rbar, dbar, s2_ur, B = simex_B)
  g_simex_Y <- fit_simex(rbar, ybar, s2_ur, B = simex_B)
  g_deming  <- fit_deming(rbar, ybar, s2_ur, s2_uy)
  g_sma_raw <- sd(ybar) / sd(rbar)

  td <- two_direction(r1, r2, y1, y2, n_boot = 0)
  est <- setNames(td$estimate, td$quantity)

  c(
    naive_OLS       = g_naive,
    RegCal_naive_h  = g_regcal,
    limma_dupCor    = g_dupcor,
    SIMEX_on_diff   = g_simex_D,
    SIMEX_on_arm    = g_simex_Y,
    Deming_TLS      = g_deming,
    Warton_SMA_raw  = g_sma_raw,
    sharedstat_fwd  = unname(est["forward"]),
    sharedstat_rev  = unname(est["reverse"]),
    sharedstat_lam  = unname(est["lambda"]),
    sharedstat_rho  = unname(est["rho"]),
    sharedstat_h    = h_ss,
    sharedstat_kap  = k_ss
  )
}

## =========================================================================
## Part 1: 2x2 Controlled Monte Carlo Benchmark (kappa in {0, >0} x rho in {1, 0.85})
## Each simulated dataset has 3 timepoints x 2 blocks (with persistent block random effect sd = 0.25)
## so limma::duplicateCorrelation(M_6col, design = ~ time, block = block) is evaluated authentically!
## =========================================================================
set.seed(20261113)
G_sim <- 3000L
n_rep <- 200L
scenarios <- list(
  list(id = "S1_rho1_kap0",    rho = 1.00, shared_sd = 0.00, priv_sd = 0.661, blk_sd = 0.25, label = "Pure scaling (rho=1), indep errors (kappa=0)"),
  list(id = "S2_rho1_kapPos",  rho = 1.00, shared_sd = 0.45, priv_sd = 0.484, blk_sd = 0.25, label = "Pure scaling (rho=1), shared baseline (kappa>0)"),
  list(id = "S3_rho085_kap0",  rho = 0.85, shared_sd = 0.00, priv_sd = 0.661, blk_sd = 0.25, label = "Cis dispersion (rho=0.85), indep errors (kappa=0)"),
  list(id = "S4_rho085_kapPos",rho = 0.85, shared_sd = 0.45, priv_sd = 0.484, blk_sd = 0.25, label = "Cis dispersion (rho=0.85), shared baseline (kappa>0)")
)
gamma_true <- 1.15

sim_rows <- list()
for (sc in scenarios) {
  lam_true <- gamma_true / sc$rho
  sd_eta <- sqrt(max(0, lam_true^2 - gamma_true^2))

  mat_est <- sapply(seq_len(n_rep), function(rep_i) {
    R <- rnorm(G_sim, 0, 1.0)
    Y <- gamma_true * R + rnorm(G_sim, 0, sd_eta)
    ## Realistic 3-timepoint x 2-block design: each block b has a baseline library (sd_t0) subtracted across t = 15, 30, 60
    sd_tot <- sqrt(sc$shared_sd^2 + sc$priv_sd^2)
    u0_shared_1 <- rnorm(G_sim, 0, sc$shared_sd / sqrt(2)); u0_shared_2 <- rnorm(G_sim, 0, sc$shared_sd / sqrt(2))
    ut_shared_1 <- rnorm(G_sim, 0, sc$shared_sd / sqrt(2)); ut_shared_2 <- rnorm(G_sim, 0, sc$shared_sd / sqrt(2))
    b0_R1 <- u0_shared_1 + rnorm(G_sim, 0, sc$priv_sd / sqrt(2))
    b0_R2 <- u0_shared_2 + rnorm(G_sim, 0, sc$priv_sd / sqrt(2))
    b0_Y1 <- u0_shared_1 + rnorm(G_sim, 0, sc$priv_sd / sqrt(2))
    b0_Y2 <- u0_shared_2 + rnorm(G_sim, 0, sc$priv_sd / sqrt(2))
    r1 <- R + ut_shared_1 + rnorm(G_sim, 0, sc$priv_sd / sqrt(2)) - b0_R1
    r2 <- R + ut_shared_2 + rnorm(G_sim, 0, sc$priv_sd / sqrt(2)) - b0_R2
    y1 <- Y + ut_shared_1 + rnorm(G_sim, 0, sc$priv_sd / sqrt(2)) - b0_Y1
    y2 <- Y + ut_shared_2 + rnorm(G_sim, 0, sc$priv_sd / sqrt(2)) - b0_Y2
    ## Companion timepoints t2, t3 in the same two blocks subtracting the same block baseline b0_R1, b0_R2
    h_dc <- NA_real_
    if (rep_i <= 30L) {
      r1_t2 <- 0.8 * R + rnorm(G_sim, 0, sd_tot / sqrt(2)) - b0_R1
      r2_t2 <- 0.8 * R + rnorm(G_sim, 0, sd_tot / sqrt(2)) - b0_R2
      r1_t3 <- 0.6 * R + rnorm(G_sim, 0, sd_tot / sqrt(2)) - b0_R1
      r2_t3 <- 0.6 * R + rnorm(G_sim, 0, sd_tot / sqrt(2)) - b0_R2
      M6 <- cbind(r1, r1_t2, r1_t3, r2, r2_t2, r2_t3)
      h_dc <- fit_limma_dupcor_panel(M6[1:1000, ])$h_sb
    }
    run_2block_comparators(r1, r2, y1, y2, h_dupcor_sb = h_dc, simex_B = 50L)
  })

  methods_eval <- c("naive_OLS", "RegCal_naive_h", "limma_dupCor", "SIMEX_on_diff", "SIMEX_on_arm", "Deming_TLS", "Warton_SMA_raw", "sharedstat_fwd")
  h_mean_emp <- mean(mat_est["sharedstat_h", ], na.rm = TRUE)
  k_mean_emp <- mean(mat_est["sharedstat_kap", ], na.rm = TRUE)
  for (m in methods_eval) {
    v <- mat_est[m, !is.na(mat_est[m, ])]
    sim_rows[[length(sim_rows) + 1L]] <- data.table(
      scenario = sc$id,
      description = sc$label,
      gamma_fwd_true = gamma_true,
      rho_true = sc$rho,
      lambda_true = round(lam_true, 4),
      mean_h = h_mean_emp,
      mean_kappa = k_mean_emp,
      method = m,
      mean_est = mean(v),
      bias = mean(v - gamma_true),
      sd_est = sd(v),
      rmse = sqrt(mean((v - gamma_true)^2)),
      sign_reversal_rate = mean(v < 1.0)
    )
  }
}
SIM_BENCH <- rbindlist(sim_rows)
fwrite(SIM_BENCH, file.path(out_dir, "comparator_simulation_benchmark.tsv"), sep = "\t")
cat("=== Simulation Head-to-Head Benchmark (gamma_true = 1.15) ===\n")
print(SIM_BENCH[, .(scenario, method, est = round(mean_est, 3), bias = round(bias, 3),
                    rmse = round(rmse, 3), rev_pct = round(100 * sign_reversal_rate, 1))])

## =========================================================================
## Part 2: Empirical Head-to-Head + Runtime on All 6 Fay 15-min Hybrids
## =========================================================================
load(file.path(DEV, "data/p1/fay_heat15.rda"))
X <- fay_heat15$X; mod <- fay_heat15$modules

## Build 3-timepoint x 2-block array R_3t on the exact same 4,284 genes from data/fay2023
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
U <- rownames(X)
stopifnot(all(U %in% rownames(cnt)))
L_blk <- lapply(1:2, function(b) {
  sb <- hs[Block == b]; y <- DGEList(cnt[U, sb$Name]); y <- calcNormFactors(y, method = "TMM")
  list(lc = log(t(t(y$counts) / (y$samples$lib.size * y$samples$norm.factors))), sb = sb)
})
resp_fn <- function(cl, tm, b) {
  sb <- L_blk[[b]]$sb; lc <- L_blk[[b]]$lc
  lc[, sb[cell == cl & Time == tm, Name]] - lc[, sb[cell == cl & Time == 0, Name]]
}

hybs <- c("Sc:Sk", "Sc:Sp", "Sc:Su", "Sk:Su", "Sp:Sk", "Sp:Su")
fay_rows <- list()
for (hb in hybs) {
  a <- strsplit(hb, ":")[[1]]
  ref <- paste0(a[1], ":", a[2]); rsp <- paste0(a[2], ":", a[1])
  r1 <- X[, ref, 1]; r2 <- X[, ref, 2]; y1 <- X[, rsp, 1]; y2 <- X[, rsp, 2]
  M6_ref <- cbind(resp_fn(ref, 15, 1), resp_fn(ref, 30, 1), resp_fn(ref, 60, 1),
                  resp_fn(ref, 15, 2), resp_fn(ref, 30, 2), resp_fn(ref, 60, 2))
  dc_fay <- fit_limma_dupcor_panel(M6_ref)
  vals <- run_2block_comparators(r1, r2, y1, y2, h_dupcor_sb = dc_fay$h_sb, simex_B = 200L)
  td_ci <- two_direction(r1, r2, y1, y2, groups = mod, n_boot = 1000, seed = 20261030)
  lo <- setNames(td_ci$lower, td_ci$quantity); hi <- setNames(td_ci$upper, td_ci$quantity)
  fay_rows[[length(fay_rows) + 1L]] <- as.data.table(as.list(vals))[, `:=`(
    hybrid = paste(a, collapse = " -> "),
    dupcor_r = dc_fay$r_cons,
    dupcor_h_sb = dc_fay$h_sb,
    fwd_lo = lo["forward"], fwd_hi = hi["forward"],
    rev_lo = lo["reverse"], rev_hi = hi["reverse"],
    pattern = attr(td_ci, "pattern")
  )]
}
FAY_BENCH <- rbindlist(fay_rows)
setcolorder(FAY_BENCH, c("hybrid", "sharedstat_h", "sharedstat_kap", "dupcor_r", "dupcor_h_sb",
                         "naive_OLS", "RegCal_naive_h", "limma_dupCor",
                         "SIMEX_on_diff", "SIMEX_on_arm", "Deming_TLS", "Warton_SMA_raw",
                         "sharedstat_fwd", "fwd_lo", "fwd_hi", "sharedstat_rev", "rev_lo", "rev_hi",
                         "sharedstat_lam", "sharedstat_rho", "pattern"))
fwrite(FAY_BENCH, file.path(out_dir, "comparator_fay15_benchmark.tsv"), sep = "\t")
cat("\n=== Fay 15-min Empirical Head-to-Head Across 8 Methods ===\n")
print(FAY_BENCH[, .(hybrid, h = round(sharedstat_h, 3), kap = round(sharedstat_kap, 3),
                    h_dup = round(dupcor_h_sb, 3), naive = round(naive_OLS, 3),
                    RegCal = round(RegCal_naive_h, 3), dupCor = round(limma_dupCor, 3),
                    SIMEX_D = round(SIMEX_on_diff, 3), SIMEX_Y = round(SIMEX_on_arm, 3),
                    Deming = round(Deming_TLS, 3), SMA = round(Warton_SMA_raw, 3),
                    ss_fwd = round(sharedstat_fwd, 3), ss_rev = round(sharedstat_rev, 3))])

## Runtime benchmark on Sc -> Sp (4,284 genes)
r1 <- X[, "Sc:Sp", 1]; r2 <- X[, "Sc:Sp", 2]; y1 <- X[, "Sp:Sc", 1]; y2 <- X[, "Sp:Sc", 2]
M6_scsp <- cbind(resp_fn("Sc:Sp", 15, 1), resp_fn("Sc:Sp", 30, 1), resp_fn("Sc:Sp", 60, 1),
                 resp_fn("Sc:Sp", 15, 2), resp_fn("Sc:Sp", 30, 2), resp_fn("Sc:Sp", 60, 2))
t_naive    <- system.time(for (i in 1:1000) { rb <- 0.5*(r1+r2); yb <- 0.5*(y1+y2); 1 + cov(yb - rb, rb)/var(rb) })[["elapsed"]]
t_regcal   <- system.time(for (i in 1:1000) { rb <- 0.5*(r1+r2); yb <- 0.5*(y1+y2); (1 + cov(yb - rb, rb)/var(rb)) / reliability_from_blocks(r1, r2)$h })[["elapsed"]]
t_sma      <- system.time(for (i in 1:1000) { sd(0.5*(y1+y2)) / sd(0.5*(r1+r2)) })[["elapsed"]]
t_ss_point <- system.time(for (i in 1:200) {
  reliability_from_blocks(r1, r2); kappa_from_blocks(r1, r2, y1, y2); two_direction(r1, r2, y1, y2, n_boot = 0)
})[["elapsed"]] * 5 # ms per call
t_ss_boot  <- system.time(two_direction(r1, r2, y1, y2, groups = mod, n_boot = 1000, seed = 1))[["elapsed"]] * 1000
t_limma    <- system.time(fit_limma_dupcor_panel(M6_scsp))[["elapsed"]] * 1000
t_simex    <- system.time(fit_simex(0.5*(r1+r2), 0.5*(y1+y2), 0.25*var(r1-r2), B = 200L))[["elapsed"]] * 1000
t_deming   <- system.time(for (i in 1:200) fit_deming(0.5*(r1+r2), 0.5*(y1+y2), 0.25*var(r1-r2), 0.25*var(y1-y2)))[["elapsed"]] * 5
RT_DT <- data.table(
  method = c("Naive OLS", "Reg. cal. (naive / h)", "Warton SMA (raw)",
             "sharedstat (h + kappa + two_direction point)", "sharedstat::two_direction (1,000 module boot)",
             "limma::duplicateCorrelation (6-library panel)", "SIMEX (B = 200)", "Deming / TLS"),
  ms_per_4284_genes = round(c(t_naive, t_regcal, t_sma, t_ss_point, t_ss_boot, t_limma, t_simex, t_deming), 2)
)
fwrite(RT_DT, file.path(out_dir, "comparator_runtime_ms.tsv"), sep = "\t")
cat("\n=== Runtime (ms on 4,284 genes) ===\n")
print(RT_DT)

## =========================================================================
## Part 3: Worked Biological Gene-Program Example on Sc x Sp 15 min
## Inspect module names in fay_heat15$modules AND gene sets via SGD / dat
## =========================================================================
cat("\nTop 10 GO-slim modules in fay_heat15$modules:\n")
print(head(sort(table(mod), decreasing = TRUE), 10))
cat("Sample rownames(X):", paste(head(rownames(X), 8), collapse = ", "), "\n")

GS <- fread(file.path(DEV, "data/genesets/p4_step27_gene_sets.tsv"))
GO <- fread(file.path(DEV, "data/sgd/go_slim_mapping.tab"), header = FALSE, sep = "\t", quote = "")
setnames(GO, c("orf", "gene", "sgdid", "aspect", "term", "goid", "ftype"))
## Map both ORF and standard gene symbol to rownames(X)
orf2nm <- unique(GO[gene != "", .(orf = toupper(orf), gene = toupper(gene))])
rn_up <- toupper(rownames(X))
match_set <- function(raw_ids) {
  raw_u <- unique(toupper(raw_ids))
  all_cands <- unique(c(raw_u, orf2nm[orf %in% raw_u, gene], orf2nm[gene %in% raw_u, orf]))
  which(rn_up %in% all_cands)
}

idx_ribi_go    <- which(mod == "ribosome biogenesis")
idx_ribi_gasch <- match_set(GS[set == "RiBi", gene])
idx_ribi_p4    <- match_set(c(GS[set == "RiBi", gene], GO[goid %in% c("GO:0042254", "GO:0006364"), orf]))
idx_iesr       <- match_set(GS[set == "iESR", gene])
idx_hsf1       <- match_set(GS[set == "Hsf1", gene])
idx_rp         <- match_set(GS[set == "RP", gene])

worked_sets <- list(
  All_4284_genes = seq_len(nrow(X)),
  RiBi_Gasch_program = idx_ribi_gasch,
  RiBi_GO_extended   = idx_ribi_p4,
  iESR_program       = idx_iesr,
  Hsf1_program       = idx_hsf1,
  RP_program         = idx_rp
)

wk_rows <- list()
for (nm_s in names(worked_sets)) {
  idx <- worked_sets[[nm_s]]
  if (length(idx) < 10) next
  grp_use <- if (length(unique(mod[idx])) >= 5) mod[idx] else NULL
  td_w <- two_direction(r1[idx], r2[idx], y1[idx], y2[idx], groups = grp_use, n_boot = 1000, seed = 20261030)
  e <- setNames(td_w$estimate, td_w$quantity); lo <- setNames(td_w$lower, td_w$quantity); hi <- setNames(td_w$upper, td_w$quantity)
  h_w <- reliability_from_blocks(r1[idx], r2[idx])$h
  k_w <- kappa_from_blocks(r1[idx], r2[idx], y1[idx], y2[idx], per = "mean")$kappa
  rbar_w <- 0.5 * (r1[idx] + r2[idx]); ybar_w <- 0.5 * (y1[idx] + y2[idx])
  naive_w <- 1 + cov(ybar_w - rbar_w, rbar_w) / var(rbar_w)
  wk_rows[[length(wk_rows) + 1L]] <- data.table(
    module = nm_s, n_genes = length(idx),
    n_boot_units = if (is.null(grp_use)) length(idx) else length(unique(grp_use)),
    h = h_w, kappa = k_w, naive_fwd = naive_w,
    fwd = e["forward"], fwd_lo = lo["forward"], fwd_hi = hi["forward"],
    rev = e["reverse"], rev_lo = lo["reverse"], rev_hi = hi["reverse"],
    lambda = e["lambda"], rho = e["rho"], pattern = attr(td_w, "pattern")
  )
}
WK_DT <- rbindlist(wk_rows)
fwrite(WK_DT, file.path(out_dir, "worked_example_scxsp15_programs.tsv"), sep = "\t")
cat("\n=== Worked Biological Example: Sc -> Sp 15 min Heat Shock ===\n")
print(WK_DT[, .(module, n_genes, h = round(h, 3), kap = round(kappa, 3), naive = round(naive_fwd, 3),
                fwd = round(fwd, 3), rev = sprintf("%.2f [%.2f, %.2f]", rev, rev_lo, rev_hi),
                lam = round(lambda, 2), rho = round(rho, 2), pattern)])

## =========================================================================
## Part 4: Reconciled Keyport Kik 2024 Table S2a_v9
## =========================================================================
S2A <- fread(file.path(PBL, "data/02_processed/hsf1/p1x_kk2024_known_truth_gain.tsv"))
S2B <- fread(file.path(PBL, "data/02_processed/hsf1/p1x_b5_reliability_centred_ci.tsv"))[dataset == "Keyport Kik 2024"]
S2_REC <- merge(
  S2A[, .(species, n_genes, h_uncentred_mean = h, h_uncentred_lo = h_lo, h_uncentred_hi = h_hi,
          single_rep_r_implied_uncentred = cor_implied,
          gain_2on1, gain_1on2, single_rep_gain_geomean = gain_geomean, gm_lo, gm_hi)],
  S2B[, .(species = arm, h_centred_mean = h_centred, h_centred_lo = lo, h_centred_hi = hi)],
  by = "species", sort = FALSE
)
S2_REC[, single_rep_r_implied_centred := h_centred_mean / (2 - h_centred_mean)]
setcolorder(S2_REC, c("species", "n_genes", "h_centred_mean", "h_centred_lo", "h_centred_hi",
                      "h_uncentred_mean", "h_uncentred_lo", "h_uncentred_hi",
                      "single_rep_r_implied_centred", "single_rep_r_implied_uncentred",
                      "gain_2on1", "gain_1on2", "single_rep_gain_geomean", "gm_lo", "gm_hi"))
fwrite(S2_REC, file.path(out_dir, "s2a_kk2024_reconciled.tsv"), sep = "\t")
cat("DONE p1_v9_comparator_benchmark.R\n")
