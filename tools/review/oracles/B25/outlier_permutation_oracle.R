# ONCO-EXPR-001 oracle: permutation p-values and SAM false discovery rate of COPA, OS, ORT and MOST.
# Labels: perm.mat of the ORIGINAL Bioconductor copa package. p-values: ORIGINAL qvalue::empPvals. FDR: the counts of Tusher et al. 2001
# (mean number of genes beyond the threshold over the permutations / number observed), written here and compared with p.adjust(pooled p, "BH").
# The statistics are written from the equations of the papers (Tomlins/Tibshirani & Hastie, Wu, Lian). empPvals(pool = TRUE) counts null
# values equal to the observed one as smaller, against its own documentation (">="); the observed values are lowered by 1e-9 to undo that.
# usage: Rscript outlier_permutation_oracle.R <matrix.tsv: gene, samples...> <number of normal samples> <B> <seed>
suppressPackageStartupMessages({ library(copa); library(qvalue) })
a <- commandArgs(TRUE); X <- as.matrix(read.table(a[1], sep = "\t", row.names = 1)); nn <- as.integer(a[2]); B <- as.integer(a[3])
cl <- rep(1:2, c(nn, ncol(X) - nn)); set.seed(as.integer(a[4])); P <- copa:::perm.mat(B, cl); m <- sum(cl == 2)
mom <- sapply(seq_len(m), function(k) { if (k == m) return(c(0, sqrt(m)))        # moments of the sum of the k largest of m normals
  f <- function(p) sapply(p, function(p) integrate(function(t) { h <- exp(dnorm(t, log = TRUE) - pnorm(t, lower = FALSE, log = TRUE)); mu <- k * h
    exp(lgamma(m + 1) - lgamma(m - k) - lgamma(k + 1) + (m - k - 1) * pnorm(t, log = TRUE) + k * pnorm(t, lower = FALSE, log = TRUE) + dnorm(t, log = TRUE)) *
      (if (p == 1) mu else k * (1 + t * h - h^2) + mu^2) }, -10, 10, rel.tol = 1e-12, subdivisions = 1000)$value)
  e <- f(1:2); c(e[1], sqrt(e[2] - e[1]^2)) })
stat <- function(h, cl) { x <- h[cl == 1]; y <- h[cl == 2]; s <- (h - median(h)) / mad(h); q <- quantile(s, c(.25, .75)); i <- q[2] - q[1]; sy <- s[cl == 2]
  qx <- quantile(x, c(.25, .75)); ix <- qx[2] - qx[1]; d <- median(c(abs(x - median(x)), abs(y - median(y)))); most <- function(v) max((cumsum(sort(v, TRUE)) / (1.4826 * d) - mom[1, ]) / mom[2, ])
  c(quantile(sy, .9), quantile(sy, .1), sum(sy[sy > q[2] + i]), sum(sy[sy < q[1] - i]), sum(y[y > qx[2] + ix] - median(x)) / d, sum(y[y < qx[1] - ix] - median(x)) / d,
    most(y - median(x)), most(median(x) - y)) }
sg <- c(1, -1, 1, -1, 1, -1, 1, 1); S <- apply(X, 1, stat, cl); N <- array(apply(P, 1, function(p) apply(X, 1, stat, p)), c(8, nrow(X), B))
for (j in 1:8) { s <- S[j, ]; t <- sg[j] * s; n <- sg[j] * matrix(N[j, , ], nrow(X)); e <- 1e-9; p <- empPvals(t - e, n, pool = FALSE); pool <- empPvals(t - e, n)
  f <- p.adjust(pool, "BH"); sam <- sapply(t, function(v) mean(colSums(n >= v - e)) / sum(t >= v - e)); sam <- sapply(t, function(v) min(1, sam[t <= v + e]))
  floor <- pool <= 1 / length(n); stopifnot(all.equal(unname(f[!floor]), unname(sam[!floor])))                                # BH on pooled p = SAM
  for (g in seq_along(s)) cat(j - 1, rownames(X)[g], sprintf("%.17g", c(s[g], p[g], pool[g], f[g])), "\n", sep = "\t") }
