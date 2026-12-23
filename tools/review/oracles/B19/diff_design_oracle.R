# DESeq2 values for the designs of diff_design_oracle.py (TRANS-DIFF-001: contrasts, likelihood-ratio test, normal prior). DESeq2
# (Debian package r-bioc-deseq2, 1.42.0) is only run here; none of its code is used in Seqeron.
#
#   python3 diff_design_oracle.py write DIR && Rscript diff_design_oracle.R DIR
#
# DIR/<name>.r.tsv: baseMean, dispersion; log2FoldChange, SE, p, padj of the last level of condition against a; the same of c against b;
# statistic, p, padj of the likelihood-ratio test; log2FoldChange and SE of lfcShrink type "normal", standard deviation of its prior;
# 1 for a gene with replaced outliers. DIR/<name>.sf.tsv: size factors; DIR/<name>.used.tsv: counts after the
# replacement of outliers. lfcShrink reads the original counts, whose outlier the fitted model does not have, so it is given these.
suppressMessages(library(DESeq2))
formulas <- list(groups = ~condition, few = ~condition, many = ~condition, batch = ~batch + condition, age = ~age + condition,
                 cross = ~batch + condition + batch:condition)
reduced <- list(groups = ~1, few = ~1, many = ~1, batch = ~batch, age = ~age, cross = ~batch + condition)
directory <- commandArgs(TRUE)[1]
for (file in sort(list.files(directory, "\\.counts\\.tsv$", full.names = TRUE))) {
  base <- sub("\\.counts\\.tsv$", "", file)
  kind <- sub("[0-9]*$", "", basename(base))
  meta <- read.table(paste0(base, ".meta.tsv"), header = TRUE, stringsAsFactors = TRUE)
  counts <- unname(as.matrix(read.table(file)))
  data <- suppressWarnings(suppressMessages(DESeqDataSetFromMatrix(counts, meta, formulas[[kind]])))
  quiet <- function(x) suppressWarnings(suppressMessages(x))
  wald <- quiet(DESeq(data, quiet = TRUE))
  last <- if (kind == "cross") "b" else "c"
  name <- paste0("condition_", last, "_vs_a")
  first <- results(wald, name = name, alpha = 0.1)
  second <- if (kind == "cross") first else results(wald, contrast = c("condition", "c", "b"), alpha = 0.1)
  ratio <- results(quiet(DESeq(data, test = "LRT", reduced = reduced[[kind]], quiet = TRUE)), alpha = 0.1)
  used <- if ("replaceCounts" %in% assayNames(wald)) assay(wald, "replaceCounts") else counts
  storage.mode(used) <- "integer"
  shrinkable <- wald
  counts(shrinkable) <- used
  shrunken <- if (kind == "cross") list(log2FoldChange = NA, lfcSE = NA) else quiet(lfcShrink(shrinkable, coef = name, type = "normal", quiet = TRUE))
  prior <- if (kind == "cross") NA else {
    p <- priorInfo(shrunken)$betaPriorVar
    sqrt(p[grep(paste0("condition.*", last), names(p))][1])
  }
  replaced <- mcols(wald)$replace
  if (is.null(replaced)) replaced <- rep(FALSE, nrow(counts))
  values <- cbind(first$baseMean, dispersions(wald), first$log2FoldChange, first$lfcSE, first$pvalue, first$padj,
                  second$log2FoldChange, second$lfcSE, second$pvalue, second$padj, ratio$stat, ratio$pvalue, ratio$padj,
                  shrunken$log2FoldChange, shrunken$lfcSE, prior, replaced %in% TRUE)
  write.table(format(values, digits = 12), paste0(base, ".r.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(format(sizeFactors(wald), digits = 15), paste0(base, ".sf.tsv"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(used, paste0(base, ".used.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  cat(basename(base), attr(dispersionFunction(wald), "fitType"), attr(dispersionFunction(wald), "dispPriorVar"), "\n")
}
