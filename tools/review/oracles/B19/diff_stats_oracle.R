# Reference values for TRANS-DIFF-001 (statistics, clustering, PCA) from R and limma. The packages are only run; their GPL source
# was not read or copied. Ubuntu packages: r-base-core, r-bioc-limma.
#   Rscript diff_stats_oracle.R
suppressMessages(library(limma)); options(digits = 16)
cat("Welch {1,2,3} vs {7,8,9}:", t.test(c(1, 2, 3), c(7, 8, 9))$p.value, " {10,12,11} vs {13,15,16}:", t.test(c(10, 12, 11), c(13, 15, 16))$p.value, "\n")
up <- function(x, N, M, n) phyper(x - 1, M, N - M, n, lower.tail = FALSE)
cat("Hypergeometric upper tail 5/100/20/10:", up(5, 100, 20, 10), " 3/1000/5/5:", up(3, 1000, 5, 5), " 60/20000/200/500:", up(60, 20000, 200, 500), "\n")
cat("trigamma 1, 0.5, 2.5:", trigamma(c(1, .5, 2.5)), "\n")
cat("p.adjust BH:", p.adjust(c(.01, NA, .04, .03, .5), "BH"), "\n")
x <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10); y <- c(2, 4, 3, 6, 8, 30, 9, 12, 11, 15)
cat("lowess f=0.5:", lowess(x, y, f = .5, iter = 3, delta = 0)$y, "\n")

m <- rbind(g1 = c(5.1, 5.3, 4.9, 7.2, 7.0, 7.4), g2 = c(8.0, 8.1, 7.9, 8.2, 8.0, 8.1), g3 = c(3.0, 4.5, 3.8, 3.9, 5.0, 4.1),
           g4 = c(6.0, 6.01, 6.02, 6.5, 6.51, 6.52), g5 = c(9.5, 8.0, 10.5, 9.9, 7.7, 10.1), g6 = c(2.2, 2.6, 2.4, 1.1, 1.5, 1.0))
moderated <- function(m) {
  f <- eBayes(lmFit(m, cbind(1, rep(0:1, each = 3)))); cat("d0", f$df.prior, "s0^2", f$s2.prior, "\n")
  print(cbind(logFC = f$coefficients[, 2], p = f$p.value[, 2], adj = p.adjust(f$p.value[, 2], "BH")))
}
cat("limma eBayes\n"); moderated(m)
cat("limma eBayes, equal variances (infinite prior df)\n")
moderated(rbind(g1 = c(1, 2, 3, 4, 5, 6), g2 = c(5, 6.1, 7.2, 6, 7.1, 8.2), g3 = c(2, 2.9, 3.8, 2.5, 3.4, 4.3)))

e <- rbind(a = c(1, 2, 3, 4, 6), b = c(2, 1, 4, 3, 7), c = c(5, 4, 3, 1, 1), d = c(9, 6, 7, 2, 1), e = c(1, 5, 1, 5, 2), f = c(2, 6, 1, 4, 3))
h <- hclust(as.dist(1 - cor(t(e))), "average"); cat("hclust heights:", h$height, "\n")
for (k in 1:5) cat("cutree k =", k, ":", cutree(h, k), "\n"); cat("cutree at r = 0.95:", cutree(h, h = .05), "\n")
r <- cor(t(e)); cat("mean correlations {a,b}:", r["a", "b"], "{c,d}:", r["c", "d"], "{e,f}:", r["e", "f"], "\n")

s <- rbind(s1 = c(2, 8, 5, 1, 3), s2 = c(3, 9, 4, 1.2, 7), s3 = c(8, 2, 5.5, 0.9, 4), s4 = c(9, 1, 4.5, 1.1, 8))
p <- prcomp(s); cat("prcomp\n"); print(p$x); print(p$rotation); print(p$sdev^2); print(p$sdev^2 / sum(p$sdev^2))
