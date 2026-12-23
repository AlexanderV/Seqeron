# ONCO-EXPR-001 oracle: encoding dimension of the ORIGINAL Bioconductor package OUTRIDER (CC BY-NC 4.0; not part of this repository).
# usage: Rscript outrider_dimension_oracle.R <counts.tsv> <seed> <frequency> <both|high|low> <q,q,... or 0 = no search> <autoencoder|pca> <out prefix>
suppressPackageStartupMessages(library(OUTRIDER)); register(SerialParam()); options(digits = 17)
a <- commandArgs(TRUE); k <- as.matrix(read.table(a[1], sep = "\t", row.names = 1)); mode(k) <- "integer"; colnames(k) <- paste0("s", seq_len(ncol(k)))
w <- function(n, x) write.table(x, paste0(a[7], n, ".tsv"), sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
ods <- estimateSizeFactors(OutriderDataSet(countData = k)); o <- suppressWarnings(estimateBestQ(ods))
w("oht", c(metadata(o)$optimalEncDim, metadata(o)$encDimTable[order(q)]$singular_values))
b <- min(dim(k)) / max(dim(k)); w("omega", OUTRIDER:::optimalSVHTCoef(b) / sqrt(OUTRIDER:::medianMarchenkoPastur(min(dim(k)), max(dim(k)))))
set.seed(as.integer(a[2])); f <- as.numeric(a[3])
i <- OUTRIDER:::injectOutliers(ods, freq = f, zScore = 3, inj = a[4], lnorm = TRUE, sdlog = log(1.6))
x <- which(assay(i, "trueCorruptions") != 0, arr.ind = TRUE)
w("inj", cbind(x[, 1:2, drop = FALSE] - 1, (assay(i, "injectedZscore") * assay(i, "trueCorruptions"))[x], counts(i)[x]))
if (a[5] != "0") { q <- as.integer(strsplit(a[5], ",")[[1]]); set.seed(as.integer(a[2]))
  r <- estimateBestQ(ods, useOHT = FALSE, params = q, freq = f, inj = a[4], implementation = a[6])
  w("aucs", as.data.frame(metadata(r)$encDimTable)[, 1:2]); w("best", metadata(r)$optimalEncDim) }
