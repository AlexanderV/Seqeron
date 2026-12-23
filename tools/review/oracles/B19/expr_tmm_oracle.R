# Reference values for TMM normalisation (TRANS-EXPR-001) from edgeR (values locked in the tests: 4.0.16). edgeR is only run here;
# none of its code is used in Seqeron.
#
#   Rscript expr_tmm_oracle.R        print the factors locked in TranscriptomeAnalyzer_TmmNormalization_Tests.cs
#   Rscript expr_tmm_oracle.R DIR    also write 400 random matrices to DIR/<n>.in.tsv (genes x samples) and their factors to
#                                    DIR/<n>.out.tsv; among them sparse ones with many ties
suppressMessages(library(edgeR))
show <- function(name, ...) cat(name, format(calcNormFactors(...), digits = 16), "\n")

counts <- matrix(c(
   10,  12,   8,  20,    0,   3,   1,   0,  150, 180, 130, 260,   45,  40,  60,  90,    7,   0,   9,  12,
  500, 640, 410, 1000,  33,  35, 300,  70,   80,  95,  70, 1600,  21,  18,  25,  44,    5,   6,   4,  11,
  260, 300, 210,  520,  64,  70,  55, 120,    0,   0,   0,   0,   12,  15,  90,  25,   98, 110,  75, 190,
   18,  25,  14,   30, 720, 810, 600, 900,    2,   4,   2,   5,   55,  60,  48, 115,   37,  41,  30,  72), ncol = 4, byrow = TRUE)
show("default", counts)
show("reference 1", counts, refColumn = 1)
show("trim 0.1/0.2", counts, logratioTrim = .1, sumTrim = .2)
sparse <- matrix(c(3,0,0, 0,5,0, 0,0,2, 0,0,1, 1,0,0, 0,2,0, 0,1,0, 2,4,1, 0,0,1, 0,0,3, 0,1,0, 6,3,4), ncol = 3, byrow = TRUE)
show("sparse", sparse)

directory <- commandArgs(TRUE)
if (length(directory) == 1) for (i in 1:400) {
  set.seed(i)
  genes <- sample(c(3, 5, 8, 20, 100, 1000, 5000), 1); samples <- sample(2:6, 1)
  mean <- exp(rnorm(genes, sample(c(-3, -1.5, 0, 2, 5), 1), 1.5)) %o% exp(rnorm(samples, 0, .5))
  k <- matrix(rpois(genes * samples, mean * exp(rnorm(genes * samples, 0, .5)) * (runif(genes) < sample(c(.3, 1), 1))), genes)
  if (any(colSums(k) == 0)) next
  write.table(k, file.path(directory, paste0(i, ".in.tsv")), sep = "\t", row.names = FALSE, col.names = FALSE)
  cat(format(suppressWarnings(calcNormFactors(k)), digits = 17), file = file.path(directory, paste0(i, ".out.tsv")), sep = "\t")
}
