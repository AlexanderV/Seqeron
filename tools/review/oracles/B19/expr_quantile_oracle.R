# Reference values for TRANS-EXPR-001 from the installed R packages limma, preprocessCore and edgeR
# (only run, their GPL/LGPL source was not read or copied). Ubuntu packages: r-bioc-limma,
# r-bioc-preprocesscore, r-bioc-edger.
#   Rscript expr_quantile_oracle.R            print the values locked in the unit tests
#   Rscript expr_quantile_oracle.R DIR        also write 200 random cases to DIR/<k>.in.csv and
#                                             DIR/<k>.out.csv (limma; columns = samples, NaN = missing)
suppressMessages({library(limma); library(preprocessCore); library(edgeR)})
options(digits = 17)
both <- function(name, m) {
  l <- normalizeQuantiles(m); p <- normalize.quantiles(m)
  cat(name, "limma and preprocessCore agree:", isTRUE(all.equal(l, p, tolerance = 1e-12)), "\n"); print(l)
}
both("wikipedia example", cbind(c(5, 2, 3, 4), c(4, 1, 4, 2), c(3, 4, 6, 8)))
both("three and four tied values", cbind(c(1, 1, 1, 5, 9), c(0, 2, 10, 20, 40), c(3, 3, 3, 3, 50)))
both("missing values", cbind(c(5, 2, NA, 4, 7), c(4, 1, 4, 2, 9), c(3, 4, 6, NA, NA)))
both("missing and tied", cbind(c(3, 3, 3, NA, 8, 8), c(1, 2, 4, 8, 16, 32), c(NA, 5, 5, 5, 0, 1)))
cat("one observed value: "); print(try(normalizeQuantiles(cbind(c(5, NA, NA), c(1, 2, 4))), silent = TRUE)[1])
cat("negative count: "); print(try(DGEList(matrix(c(-1, 2), 2)), silent = TRUE)[1])
cat("missing count: "); print(try(DGEList(matrix(c(NA, 2), 2)), silent = TRUE)[1])

# Worked example of Pimentel (2014), "What the FPKM?" (formulas TPM and FPKM with effective lengths).
counts <- c(4250, 3300, 200, 1750, 50, 0); len <- c(900, 1020, 2000, 770, 3000, 1777); eff <- len - 203.7 + 1
cat("Pimentel TPM\n"); print(counts / eff / sum(counts / eff) * 1e6)
cat("Pimentel FPKM (edgeR rpkm)\n"); print(rpkm(matrix(counts, ncol = 1), gene.length = eff)[, 1])
cat("annotated-length FPKM (edgeR rpkm)\n"); print(rpkm(matrix(counts, ncol = 1), gene.length = len)[, 1])

dir <- commandArgs(TRUE)
if (length(dir) == 1) {
  set.seed(1928)
  for (k in 1:200) {
    n <- sample(2:40, 1); s <- sample(1:6, 1)
    m <- matrix(if (k %% 2) sample(0:9, n * s, TRUE) else round(rnorm(n * s), 3), n)
    if (k %% 3 == 0) for (j in 1:s) if (n > 4) m[sample(n, sample(0:(n - 3), 1)), j] <- NA
    write.table(m, file.path(dir, paste0(k, ".in.csv")), sep = ",", na = "NaN", row.names = FALSE, col.names = FALSE)
    write.table(normalizeQuantiles(m), file.path(dir, paste0(k, ".out.csv")), sep = ",", na = "NaN", row.names = FALSE, col.names = FALSE)
  }
}
