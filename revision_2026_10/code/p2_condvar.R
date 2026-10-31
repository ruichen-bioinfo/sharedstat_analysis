## P2: condition-specific-variance (Welch-type) intervals for the drug-plus-depletion contrast r_c, next to the pooled ones.
src <- readLines("code/p2_ncr.R"); eval(parse(text = src[1:(grep("^score <- function", src))]))
G4 <- c("HSF1.KD", "Wildtype", "Double.KDKO", "MSN24.KO"); w <- c(.5, -.5, .5, -.5)
O <- rbindlist(lapply(names(SETS), function(s) { D <- data.table(SM[, .(knockout, cond)], z = score(E, SETS[[s]], ref))
  rbindlist(lapply(c("25_0", "37_10", "37_30", "42_10", "42_30"), function(c) {
    st <- D[cond == c, .(m = mean(z), v = var(z), n = .N), by = knockout][match(G4, knockout)]
    est <- sum(w * st$m); se2 <- sum(w^2 * st$v / st$n); df <- se2^2 / sum((w^2 * st$v / st$n)^2 / (st$n - 1))
    data.table(set = s, cond = c, r = est, lo_cond = est - qt(.975, df) * sqrt(se2), hi_cond = est + qt(.975, df) * sqrt(se2), df_cond = df) })) }))
P <- fread("out/p2_ncr_class_scores.tsv")[, .(set, cond, lo_pooled = r_lo, hi_pooled = r_hi)]
O <- merge(O, P, by = c("set", "cond")); O[, conclusion_changes := (lo_pooled > 0 | hi_pooled < 0) != (lo_cond > 0 | hi_cond < 0)]
fwrite(O, "out/p2_condvar.tsv", sep = "\t"); print(O[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
