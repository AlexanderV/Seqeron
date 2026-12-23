# Reference values for the trends of TRANS-DIFF-001: local regression (locfit), natural spline (splines) and limma-trend. The packages
# are only run; their GPL source was not read or copied. Ubuntu packages: r-cran-locfit, r-bioc-limma.
#   Rscript diff_trend_oracle.R
#   Rscript diff_trend_oracle.R deseq2 DIR   (about 10 minutes; DIR from "diff_count_model_oracle.py deseq2 DIR") writes 1500 random
#     inputs of the trend fit to DIR/trend.in.tsv (input, mean, dispersion) and the choice of DESeq2 to DIR/trend.out.tsv, and repeats
#     the choice for design 8v7s55 with slightly changed dispersions
suppressMessages({library(locfit); library(limma); library(splines)}); options(digits = 16)

if (identical(commandArgs(TRUE)[1], "deseq2")) {
  suppressMessages(library(DESeq2)); directory <- commandArgs(TRUE)[2]; set.seed(11)
  trend <- function(mean, dispersion) {
    d <- DESeqDataSetFromMatrix(matrix(1L, length(mean), 6), data.frame(c = factor(rep(1:2, each = 3))), ~c); sizeFactors(d) <- rep(1, 6)
    mcols(d) <- cbind(mcols(d), DataFrame(baseMean = mean, baseVar = 1, allZero = FALSE, dispGeneEst = dispersion))
    attributes(dispersionFunction(estimateDispersionsFit(d, quiet = TRUE)))[c("fitType", "coefficients")]
  }
  quiet <- function(e) suppressMessages(suppressWarnings(e)); input <- output <- list()
  for (i in 1:1500) {
    n <- sample(c(8, 15, 30, 60, 200), 1); s <- sample(c(.5, 1, 1.5, 2), 1); m <- exp(rnorm(n, 4, 1.8))
    d <- pmin(10, (runif(1, 0, .1) + runif(1, 0, 6) / m) * exp(rnorm(n, 0, s))); r <- quiet(trend(m, d)); input[[i]] <- cbind(i, m, d)
    output[[i]] <- data.frame(i, type = r$fitType, a = c(r$coefficients, NA)[1], b = c(r$coefficients, NA, NA)[2])
  }
  write.table(do.call(rbind, input), file.path(directory, "trend.in.tsv"), sep = "\t", row.names = FALSE, col.names = FALSE)
  write.table(do.call(rbind, output), file.path(directory, "trend.out.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

  counts <- unname(as.matrix(read.table(file.path(directory, "8v7s55_8.in.tsv")))); group <- factor(rep(1:2, c(8, 7)))
  d <- quiet(estimateDispersionsGeneEst(estimateSizeFactors(DESeqDataSetFromMatrix(counts, data.frame(group), ~group)), quiet = TRUE))
  m <- mcols(d)$baseMean; e <- mcols(d)$dispGeneEst; set.seed(1)
  for (change in c(1e-4, 1e-2)) {
    types <- replicate(30, quiet(trend(m, ifelse(e > 1e-6, e * exp(rnorm(length(e), 0, change)), e)))$fitType); cat("change", change, "\n"); print(table(types))
  }
  quit()
}

x <- c(1.2, 1.9, 2.3, 2.4, 3.1, 3.6, 4.0, 4.4, 5.2, 5.9, 6.1, 7.5, 8.8, 9.0); y <- round(1 / x + .4 * sin(3 * x), 3)
at <- c(-1, 1.2, 1.5, 2.35, 3.3, 4.7, 6.7, 9, 12)
cat("y:", y, "\nlocfit, weights x^2:", predict(locfit(y ~ x, weights = x^2), at), "\n")
cat("locfit, 6 points, weights 1:", predict(locfit(y[1:6] ~ x[1:6]), at[2:5]), "\n")
for (df in 2:4) cat("natural spline, df", df, ":", predict(lm(y ~ ns(x, df = df - 1)), data.frame(x = at)), "\n")

# Deterministic log2 values with a variance that falls with the mean.
values <- function(genes, first, second) t(sapply(seq_len(genes), function(i) sapply(seq_len(first + second), function(j)
  1 + 12 * i / genes + (.1 + 2 * exp(-4 * i / genes)) * sin(1.3 * i * i + 2.1 * i * j) * ifelse(i %% 4 == 0, 3, 1) + ifelse(i %% 5 == 0 && j > first, 1, 0))))
for (d in list(c(5, 3, 3), c(12, 4, 2), c(40, 3, 3), c(35, 1, 2))) {
  m <- values(d[1], d[2], d[3]); f <- eBayes(lmFit(m, cbind(1, rep(0:1, d[2:3]))), trend = TRUE); s <- unique(round(seq(1, d[1], len = 6)))
  cat("limma-trend", d, "d0", f$df.prior, "\n  genes", s, "\n  s0^2", f$s2.prior[s], "\n  p", f$p.value[s, 2], "\n")
}
