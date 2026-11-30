#!/usr/bin/env Rscript
# SEQC shared-baseline (kappa > 0) and log2(CPM + 1) thinning series, plus Poisson-lognormal count simulation.
suppressPackageStartupMessages(library(data.table))

PBL <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
PROJ <- Sys.getenv("SHAREDSTAT_ANALYSIS_ROOT", ".")
library(sharedstat)
for (fn in list.files(PKG_R, pattern = "\\.R$", full.names = TRUE)) {
  source(fn)
}

OUT_DIR <- file.path(PROJ, "analysis_p1/results")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------------------
## Part 1: SEQC T4 (shared baseline, kappa > 0) and T5 (log2(CPM + 1)) summary
## ---------------------------------------------------------------------------
bgi <- fread(file.path(PBL, "data/02_processed/hsf1/p1_seqc_bgi_levels.tsv"))
may <- fread(file.path(PBL, "data/02_processed/hsf1/p1_seqc_may_levels.tsv"))
vbgi <- fread(file.path(PBL, "data/02_processed/hsf1/p1_seqc_bgi_verdicts.tsv"))
vmay <- fread(file.path(PBL, "data/02_processed/hsf1/p1_seqc_may_verdicts.tsv"))

lev_all <- rbindlist(list(bgi, may))
g_truth_map <- c(BGI = vbgi$gamma_truth[1], MAY = vmay$gamma_truth[1])
g_log0_map <- c(
  BGI = bgi[level == 0L, t5_gamma_iv],
  MAY = may[level == 0L, t5_gamma_iv]
)

lev_all[, gamma_linear_truth := g_truth_map[site]]
lev_all[, t4_h := (t4_pred - t4_kappa) / gamma_linear_truth]
lev_all[, t4_gap := t4_gamma_naive - t4_pred]
lev_all[, t4_gap_rel_pct := 100 * t4_gap / t4_pred]

lev_all[, t5_gamma_log0 := g_log0_map[site]]
lev_all[, t5_rev_h := 1 / t5_gamma_log0]
lev_all[, t5_pred := t5_gamma_log0 * t5_h]
lev_all[, t5_gap := t5_gamma_naive - t5_pred]
lev_all[, t5_gap_rel_pct := 100 * t5_gap / t5_pred]

fwrite(lev_all, file.path(OUT_DIR, "seqc_t4_t5_levels.tsv"), sep = "\t")

sum_site <- function(dt, sname) {
  judged_lin <- dt[h >= 0.10]
  judged_t5  <- dt[t5_h >= 0.10]
  fs3_t5     <- dt[first_stage >= 0.30]
  l8 <- dt[level == 8L]
  l9 <- dt[level == 9L]
  data.table(
    site = sname,
    n_levels = nrow(dt),
    n_judged_linear = nrow(judged_lin),
    gamma_linear_truth = dt$gamma_linear_truth[1],
    t4_kappa_min = min(dt$t4_kappa),
    t4_kappa_max = max(dt$t4_kappa),
    t4_kappa_max_judged = max(judged_lin$t4_kappa),
    t4_max_abs_rel_gap_judged_pct = max(abs(judged_lin$t4_gap_rel_pct)),
    t5_gamma_iv_full = dt[level == 0L, t5_gamma_iv],
    t5_gamma_naive_full = dt[level == 0L, t5_gamma_naive],
    t5_h_full = dt[level == 0L, t5_h],
    t5_rev_threshold_h = dt$t5_rev_h[1],
    t5_gamma_iv_min_fs03 = min(fs3_t5$t5_gamma_iv),
    t5_gamma_iv_max_fs03 = max(fs3_t5$t5_gamma_iv),
    t5_max_abs_rel_gap_h020_pct = max(abs(dt[t5_h >= 0.20, t5_gap_rel_pct])),
    t5_level8_h = l8$t5_h,
    t5_level8_naive = l8$t5_gamma_naive,
    t5_level9_h = l9$t5_h,
    t5_level9_naive = l9$t5_gamma_naive
  )
}

seqc_sum <- rbindlist(list(sum_site(lev_all[site == "BGI"], "BGI"), sum_site(lev_all[site == "MAY"], "MAY")))
fwrite(seqc_sum, file.path(OUT_DIR, "seqc_t4_t5_summary.tsv"), sep = "\t")

## Sanity checks on SEQC T4 & T5
stopifnot(
  all(seqc_sum$t4_max_abs_rel_gap_judged_pct < 7.0),
  all(seqc_sum$t5_level8_h > seqc_sum$t5_rev_threshold_h),
  all(seqc_sum$t5_level8_naive > 1.0),
  all(seqc_sum$t5_level9_h < seqc_sum$t5_rev_threshold_h),
  all(seqc_sum$t5_level9_naive < 1.0)
)

## ---------------------------------------------------------------------------
## Part 2: Log-scale Poisson-lognormal sequencing count simulation
## ---------------------------------------------------------------------------
set.seed(20261112L)
G <- 3000L
N_REP <- 300L
depths <- c(5000000, 1000000, 250000, 80000)
gammas <- c(1.1, 1.3)
modes <- c("split_baseline", "shared_baseline")

sim_one <- function(gamma_true, lib_depth, mode_name) {
  ## Baseline log-expression across 3,000 genes and true log2 response R (SD = 0.60)
  mu_g <- rnorm(G, mean = -8.5, sd = 1.4)
  R_true <- rnorm(G, mean = 0.0, sd = 0.60)
  delta_g <- rnorm(G, mean = 0.0, sd = 0.15)
  A_true <- gamma_true * R_true + delta_g
  S_true <- R_true + rnorm(G, mean = 0.0, sd = 0.35)

  draw_lib <- function(log2_fold) {
    ## Overdispersed biological/library noise (SD = 0.08 on natural-log scale) + Poisson reads
    eta <- mu_g + log(2) * log2_fold + rnorm(G, 0, 0.08)
    p <- exp(eta); p <- p / sum(p)
    cnt <- rpois(G, lambda = lib_depth * p)
    log2(cnt / sum(cnt) * 1e6 + 1)
  }

  ## Two replicate blocks for reference arm (ref0_1, ref1_1; ref0_2, ref1_2)
  ref0_1 <- draw_lib(rep(0, G)); ref1_1 <- draw_lib(R_true)
  ref0_2 <- draw_lib(rep(0, G)); ref1_2 <- draw_lib(R_true)
  c1 <- ref1_1 - ref0_1
  c2 <- ref1_2 - ref0_2
  R_hat <- (c1 + c2) / 2

  ## Response arm: either independent baseline libraries (kappa = 0) or shared ref0_1, ref0_2 (kappa > 0)
  rsp1_1 <- draw_lib(A_true); rsp1_2 <- draw_lib(A_true)
  if (mode_name == "split_baseline") {
    rsp0_1 <- draw_lib(rep(0, G)); rsp0_2 <- draw_lib(rep(0, G))
  } else {
    rsp0_1 <- ref0_1; rsp0_2 <- ref0_2
  }
  y1 <- rsp1_1 - rsp0_1
  y2 <- rsp1_2 - rsp0_2
  Y_hat <- (y1 + y2) / 2
  e_hat <- Y_hat - R_hat

  ## Independent instrument library pair
  ins0 <- draw_lib(rep(0, G)); ins1 <- draw_lib(S_true)
  S_hat <- ins1 - ins0

  h_est <- reliability_from_blocks(c1, c2, center = TRUE)$h
  kap_est <- kappa_from_blocks(c1, c2, y1, y2)$kappa
  g_naive <- 1 + cov(e_hat, R_hat) / var(R_hat)
  g_adj <- (g_naive - kap_est) / h_est
  iv_res <- iv_gain(e_hat, R_hat, S_hat)

  ## Population projection on log2(CPM+1) at infinite depth differs slightly near +1 pseudocount
  ## for low-count genes; measure realized noiseless log2(CPM+1) projection on the same mu_g, R_true, A_true:
  p0 <- exp(mu_g); p0 <- p0 / sum(p0)
  pR <- exp(mu_g + log(2) * R_true); pR <- pR / sum(pR)
  pA <- exp(mu_g + log(2) * A_true); pA <- pA / sum(pA)
  R_pop <- log2(pR * 1e6 + 1) - log2(p0 * 1e6 + 1)
  A_pop <- log2(pA * 1e6 + 1) - log2(p0 * 1e6 + 1)
  g_pop <- cov(A_pop, R_pop) / var(R_pop)

  c(h = h_est, kappa = kap_est, g_pop = g_pop, g_naive = g_naive,
    pred = g_pop * h_est + kap_est, g_adj = g_adj, g_iv = iv_res$gamma_hat,
    wrong_dir = as.numeric(g_naive < 1))
}

sim_rows <- list()
for (gm in gammas) {
  for (md in modes) {
    for (dp in depths) {
      mat <- replicate(N_REP, sim_one(gm, dp, md))
      m <- rowMeans(mat)
      s <- apply(mat, 1, sd)
      rev_thr <- (1 - m["kappa"]) / m["g_pop"]
      sim_rows[[length(sim_rows) + 1L]] <- data.table(
        gamma_input = gm,
        baseline_mode = md,
        library_depth = as.integer(dp),
        n_genes = G,
        n_reps = N_REP,
        gamma_pop_logcpm = m["g_pop"],
        mean_h = m["h"],
        mean_kappa = m["kappa"],
        reversal_threshold_h = rev_thr,
        mean_gamma_naive = m["g_naive"],
        sd_gamma_naive = s["g_naive"],
        mean_pred_gamma_h_plus_kappa = m["pred"],
        abs_diff_naive_vs_pred = abs(m["g_naive"] - m["pred"]),
        mean_gamma_h_kappa_adj = m["g_adj"],
        sd_gamma_h_kappa_adj = s["g_adj"],
        abs_bias_h_kappa_adj = abs(m["g_adj"] - m["g_pop"]),
        mean_gamma_iv = m["g_iv"],
        sd_gamma_iv = s["g_iv"],
        abs_bias_iv = abs(m["g_iv"] - m["g_pop"]),
        pct_naive_below_1 = 100 * m["wrong_dir"]
      )
    }
  }
}

sim_dt <- rbindlist(sim_rows)
fwrite(sim_dt, file.path(OUT_DIR, "logscale_poisson_sim.tsv"), sep = "\t")

cat("=== SEQC T4 & T5 Summary ===\n")
print(seqc_sum)
cat("\n=== Log-scale Poisson-lognormal simulation (max |naive - (gamma*h + kappa)|) ===\n")
cat(sprintf("max abs diff naive vs (gamma_pop * h + kappa): %.5f\n", max(sim_dt$abs_diff_naive_vs_pred)))
cat(sprintf("max abs bias (naive - kappa)/h vs gamma_pop:  %.5f\n", max(sim_dt$abs_bias_h_kappa_adj)))
print(sim_dt[, .(gamma_input, baseline_mode, library_depth,
                 gamma_pop = round(gamma_pop_logcpm, 3),
                 h = round(mean_h, 3), kappa = round(mean_kappa, 3),
                 rev_h = round(reversal_threshold_h, 3),
                 naive = round(mean_gamma_naive, 3),
                 pred = round(mean_pred_gamma_h_plus_kappa, 3),
                 adj = round(mean_gamma_h_kappa_adj, 3),
                 pct_lt1 = round(pct_naive_below_1, 1))])
stopifnot(max(sim_dt$abs_diff_naive_vs_pred) < 0.01)
cat("ALL CHECKS PASSED\n")
