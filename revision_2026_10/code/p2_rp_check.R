src <- readLines("code/p2_ncr.R"); eval(parse(text = src[1:grep("^cat\\(\"set sizes", src)]))
score <- function(Emat, g, r) apply(Emat[g, , drop = FALSE], 2, median) - apply(Emat[r, , drop = FALSE], 2, median)
for (s in c("RP", "NCR_all")) { D <- data.table(SM[, .(knockout, cond, replicate)], z = score(E, SETS[[s]], ref))
  cat("==", s, "\n"); print(dcast(D, cond ~ knockout + replicate, value.var = "z", fun = function(x) round(x, 2))) }

fwrite(data.table(SM[, .(knockout, cond)], z = score(E, SETS[["RP"]], ref)), "out/p2_rp_library_scores.tsv", sep = "\t")
