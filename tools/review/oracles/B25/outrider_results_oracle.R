# ONCO-EXPR-001 oracle: expression filter, FDR within genes of interest and results of the ORIGINAL package OUTRIDER (CC BY-NC 4.0; not included).
# usage: Rscript outrider_results_oracle.R <counts.tsv> <lengths.txt, one per gene> <fpkm cutoff> <percentile> <every n-th gene is of interest> <q> <out prefix> <largest FDR> <smallest |z|>
suppressPackageStartupMessages(library(OUTRIDER)); register(SerialParam()); options(digits = 17)
a <- commandArgs(TRUE); k <- as.matrix(read.table(a[1], sep = "\t", row.names = 1)); mode(k) <- "integer"; colnames(k) <- paste0("s", seq_len(ncol(k)))
w <- function(n, x) write.table(x, paste0(a[7], n, ".tsv"), sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
ods <- OutriderDataSet(countData = k); mcols(ods)$basepairs <- scan(a[2], quiet = TRUE)
f <- filterExpression(ods, fpkmCutoff = as.numeric(a[3]), percentile = as.numeric(a[4]), filterGenes = TRUE); w("passed", (rownames(ods) %in% rownames(f)) + 0)
ods <- estimateSizeFactors(ods[rowSums(k) >= ncol(k) / 100 & rowSums(k) > 0, ]); ods <- controlForConfounders(ods, q = as.integer(a[6]), implementation = "pca")
ods <- fit(ods); g <- rownames(ods)[seq(1, nrow(ods), by = as.integer(a[5]))]; s <- rep(list(g), ncol(ods)); names(s) <- colnames(ods); s[[2]] <- NULL
ods <- computeZscores(computePvalues(ods, subsets = list(x = s))); w("sub", padj(ods, subsetName = "x")); w("norm", counts(ods, normalized = TRUE)); w("p", pValue(ods))
r <- as.data.frame(OUTRIDER:::compileResults.OUTRIDER(ods, padjCutoff = as.numeric(a[8]), zScoreCutoff = as.numeric(a[9]), round = FALSE)); r$sampleID <- as.integer(sub("s", "", r$sampleID)) - 1
w("res", r[, c("geneID", "sampleID", "pValue", "padjust", "zScore", "l2fc", "rawcounts", "normcounts")])
