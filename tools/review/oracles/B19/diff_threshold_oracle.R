# Tests against a fold-change threshold of TRANS-DIFF-001. DESeq2 (Debian package r-bioc-deseq2, 1.42.0) and limma (r-bioc-limma,
# 3.58.1) are only run here; none of their code is used in Seqeron.
#
#   Rscript diff_threshold_oracle.R limma        print the values of treat locked in the tests of the moderated t-test
#   python3 diff_design_oracle.py write DIR && Rscript diff_threshold_oracle.R DIR
#
# For every design DIR/<name>.counts.tsv writes DIR/<name>.thr.tsv: p of the last level of condition against b (a for cross) with
# lfcThreshold 0.7 and altHypothesis greaterAbs, lessAbs, greater, less, and the four padj (alpha 0.1).
arguments <- commandArgs(TRUE)
if (arguments[1] == "limma") {
  suppressMessages(library(limma)); options(digits = 12)
  m <- rbind(g1 = c(5.1, 5.3, 4.9, 7.2, 7.0, 7.4), g2 = c(8.0, 8.1, 7.9, 8.2, 8.0, 8.1), g3 = c(3.0, 4.5, 3.8, 3.9, 5.0, 4.1),
             g4 = c(6.0, 6.01, 6.02, 6.5, 6.51, 6.52), g5 = c(9.5, 8.0, 10.5, 9.9, 7.7, 10.1), g6 = c(2.2, 2.6, 2.4, 1.1, 1.5, 1.0))
  for (threshold in c(0.1, 0.5, 1)) {
    p <- treat(lmFit(m, cbind(1, rep(0:1, each = 3))), lfc = threshold)$p.value[, 2]
    cat("lfc", threshold, "p", p, "\n        BH", p.adjust(p, "BH"), "\n")
  }
  # The deterministic values of diff_trend_oracle.R: 40 genes, 3 against 3 samples.
  values <- t(sapply(1:40, function(i) sapply(1:6, function(j) 1 + 12 * i / 40 + (.1 + 2 * exp(-4 * i / 40)) * sin(1.3 * i * i + 2.1 * i * j) *
    ifelse(i %% 4 == 0, 3, 1) + ifelse(i %% 5 == 0 && j > 3, 1, 0))))
  genes <- unique(round(seq(1, 40, len = 6)))
  cat("trend, lfc 0.1: genes", genes, "p", treat(lmFit(values, cbind(1, rep(0:1, each = 3))), lfc = 0.1, trend = TRUE)$p.value[genes, 2], "\n")
  quit()
}

suppressMessages(library(DESeq2))
formulas <- list(groups = ~condition, few = ~condition, many = ~condition, batch = ~batch + condition, age = ~age + condition,
                 cross = ~batch + condition + batch:condition)
quiet <- function(x) suppressWarnings(suppressMessages(x))
for (file in sort(list.files(arguments[1], "\\.counts\\.tsv$", full.names = TRUE))) {
  base <- sub("\\.counts\\.tsv$", "", file)
  kind <- sub("[0-9]*$", "", basename(base))
  meta <- read.table(paste0(base, ".meta.tsv"), header = TRUE, stringsAsFactors = TRUE)
  data <- quiet(DESeq(DESeqDataSetFromMatrix(unname(as.matrix(read.table(file))), meta, formulas[[kind]]), quiet = TRUE))
  tests <- lapply(c("greaterAbs", "lessAbs", "greater", "less"), function(alternative)
    if (kind == "cross") results(data, name = "condition_b_vs_a", lfcThreshold = .7, altHypothesis = alternative, alpha = .1)
    else results(data, contrast = c("condition", "c", "b"), lfcThreshold = .7, altHypothesis = alternative, alpha = .1))
  values <- cbind(sapply(tests, function(r) r$pvalue), sapply(tests, function(r) r$padj))
  write.table(format(values, digits = 8), paste0(base, ".thr.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
