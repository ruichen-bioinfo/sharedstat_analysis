## External Msn2/4 class split by P2 heat class (audit C25).
src <- readLines("code/p2_external_msn.R"); eval(parse(text = src[1:(grep("^G4 <- c", src) - 1)]))
cls <- U[match(SETS$ext_all, gene), cls]
sub <- list(not_induced = SETS$ext_all[cls %in% "not_induced"], heat_class = SETS$ext_all[!is.na(cls) & cls != "not_induced"], unclassified = SETS$ext_all[is.na(cls)])
OUTS <- NULL
for (s in names(sub)) { g <- sub[[s]]; sc <- apply(E[g, ], 2, median) - apply(E[ref, ], 2, median)
  D <- data.table(SM[, .(knockout, cond)], z = sc)[cond == "37_30", .(m = mean(z)), by = knockout]
  I <- D[knockout == "Double.KDKO", m] - D[knockout == "HSF1.KD", m] - D[knockout == "MSN24.KO", m] + D[knockout == "Wildtype", m]
  cat(s, "n", length(g), "I(37/30)", round(I, 3), "\n"); OUTS <- rbind(OUTS, data.frame(s, length(g), round(I, 3))) }
write.table(OUTS, "out/p2_external_split.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
