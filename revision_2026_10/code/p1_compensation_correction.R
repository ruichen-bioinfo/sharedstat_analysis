src <- readLines("code/p1_fay_blocks_loader.R"); stop_at <- grep("^crosses <- combn", src); eval(parse(text = src[1:(stop_at - 1)]))
crosses <- combn(SP, 2); o <- NULL
for (j in 1:6) { A <- crosses[1,j]; B <- crosses[2,j]; for (it in 1:3) { f <- function(g) sapply(1:2, g)
 P <- f(function(b) R[, paste0(A,":",A), it, b] - R[, paste0(B,":",B), it, b]); C <- f(function(b) R[, paste0(A,":",B), it, b] - R[, paste0(B,":",A), it, b]); Tm <- P - C
 fr <- (cor(C[,1], Tm[,2]) + cor(C[,2], Tm[,1]))/2
 h1 <- function(X) cov(X[,1],X[,2])/sqrt(var(X[,1])*var(X[,2])); hc <- h1(C); ht <- h1(Tm); sb <- function(h) 2*h/(1+h)
 o <- rbind(o, c(fr=fr, single=fr/sqrt(hc*ht), mean2=fr/sqrt(sb(hc)*sb(ht)))) } }
print(round(apply(o,2,median),3)); write.table(t(apply(o,2,median)), "out/p1_compensation_correction.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
