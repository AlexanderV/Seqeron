# Second oracle of the negative binomial model of TRANS-DIFF-001: DESeq2 (Debian package r-bioc-deseq2, 1.42.0). DESeq2 is only
# run here; none of its code is used in Seqeron.
#
#   python3 diff_count_model_oracle.py deseq2 DIR && Rscript diff_deseq2_oracle.R DIR
#
# For every DIR/<name>_<samples of condition 1>.in.tsv (genes x samples) prints the type of the trend, its coefficients, the prior
# variance of the dispersions and the squared robust deviation of the residuals, and writes DIR/<name>.r.tsv: baseMean,
# log2FoldChange, SE, dispersion, p, padj (alpha 0.1), gene-wise dispersion, trend.
suppressMessages(library(DESeq2))
directory <- commandArgs(TRUE)[1]
for (file in sort(list.files(directory, "\\.in\\.tsv$", full.names = TRUE))) {
  base <- sub("\\.in\\.tsv$", "", file)
  first <- as.integer(sub(".*_", "", base))
  counts <- unname(as.matrix(read.table(file)))
  condition <- factor(rep(c("a", "b"), c(first, ncol(counts) - first)))
  data <- suppressWarnings(suppressMessages(
    DESeq(DESeqDataSetFromMatrix(counts, data.frame(condition), ~condition), quiet = TRUE)))
  r <- results(data, alpha = 0.1)
  trend <- dispersionFunction(data)
  cat(basename(base), attr(trend, "fitType"), attr(trend, "coefficients"), attr(trend, "dispPriorVar"),
      attr(trend, "varLogDispEsts"), "\n")
  values <- cbind(r$baseMean, r$log2FoldChange, r$lfcSE, dispersions(data), r$pvalue, r$padj,
                  mcols(data)$dispGeneEst, mcols(data)$dispFit)
  write.table(format(values, digits = 10), paste0(base, ".r.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
