# ONCO-EXPR-001 oracle: runs the ORIGINAL Bioconductor copa package (copa, copaPerm) and prints gene pairs and permutation results.
# No package code is stored. usage: Rscript copa_pairs_oracle.R <matrix.tsv: gene, samples...> <number of normal samples> <cutoff> <max.overlap>
#        <norm.count> <pct> <outlier.num> <gene.pairs> <B> <seed>
suppressPackageStartupMessages(library(copa))
a <- commandArgs(TRUE); v <- as.numeric(a[-1])
X <- as.matrix(read.table(a[1], sep = "\t", row.names = 1)); cl <- rep(1:2, c(v[1], ncol(X) - v[1]))
r <- tryCatch(copa(X, cl, v[2], v[3], v[4], v[5]), error = function(e) NULL)
if (is.null(r)) { cat("error\n"); quit() }
g <- rownames(r$mat); p <- matrix(r$ord.prs, ncol = 2)
q <- apply(r$mat[, cl == 2], 1, quantile, .75) - apply(r$mat[, cl == 1], 1, quantile, .75)
for (i in seq_len(nrow(p))) cat("pair", g[p[i, 1]], g[p[i, 2]], r$pr.sums[i], sprintf("%.17g", q[p[i, 1]] + q[p[i, 2]]), sep = "\t", "\n")
set.seed(v[9]); s <- copaPerm(X, r, v[6], v[7], B = v[8], pval = TRUE, verbose = FALSE)
cat("perm", s$out, "\n", sep = "\t"); cat("p", sprintf("%.17g", c(s$p.value, s$fdr)), "\n", sep = "\t")
