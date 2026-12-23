# Fold-change shrinkage with the Cauchy prior and s-values of TRANS-DIFF-001 from apeglm 1.24.0 (Bioconductor 3.18, GPL-2) through
# lfcShrink of DESeq2 1.42.0. Both are only run here: their source was neither read nor copied. apeglm is no Debian package; install it
# and its one missing dependency from source into a library of your own:
#   https://bioconductor.org/packages/3.18/bioc/src/contrib/apeglm_1.24.0.tar.gz
#   https://cran.r-project.org/src/contrib/Archive/RcppNumerical/RcppNumerical_0.7-0.tar.gz (or the current version)
#   R CMD INSTALL -l LIBRARY RcppNumerical_0.7-0.tar.gz apeglm_1.24.0.tar.gz
#
#   python3 diff_design_oracle.py write DIR && Rscript diff_apeglm_oracle.R LIBRARY DIR
#
# DIR/<name>.ape.tsv: for the last level of condition against a the mode and posterior deviation (log2 scale), false sign rate, s-value,
# scale of the prior (log2 scale) and the dispersion used. Genes with replaced outliers are given the replaced counts, as in
# diff_design_oracle.R.
arguments <- commandArgs(TRUE)
.libPaths(c(arguments[1], .libPaths()))
suppressMessages({library(DESeq2); library(apeglm)})
formulas <- list(groups = ~condition, few = ~condition, many = ~condition, batch = ~batch + condition, age = ~age + condition,
                 cross = ~batch + condition + batch:condition)
quiet <- function(x) suppressWarnings(suppressMessages(x))
for (file in sort(list.files(arguments[2], "\\.counts\\.tsv$", full.names = TRUE))) {
  base <- sub("\\.counts\\.tsv$", "", file)
  kind <- sub("[0-9]*$", "", basename(base))
  meta <- read.table(paste0(base, ".meta.tsv"), header = TRUE, stringsAsFactors = TRUE)
  data <- quiet(DESeq(DESeqDataSetFromMatrix(unname(as.matrix(read.table(file))), meta, formulas[[kind]]), quiet = TRUE))
  if ("replaceCounts" %in% assayNames(data)) {
    used <- assay(data, "replaceCounts"); storage.mode(used) <- "integer"
    counts(data) <- used
  }
  coefficient <- if (kind == "cross") "condition_b_vs_a" else "condition_c_vs_a"
  shrunken <- quiet(lfcShrink(data, coef = coefficient, type = "apeglm", svalue = TRUE, returnList = TRUE, quiet = TRUE))
  scale <- shrunken$fit$prior.control$prior.scale / log(2)
  values <- cbind(shrunken$res$log2FoldChange, shrunken$res$lfcSE, shrunken$fit$fsr[, 1], shrunken$res$svalue, scale, dispersions(data))
  write.table(format(values, digits = 9), paste0(base, ".ape.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
