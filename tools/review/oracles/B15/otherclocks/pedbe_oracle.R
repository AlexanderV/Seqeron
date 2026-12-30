# R5-A7: PedBE oracle = the code of kobor-lab/Public-Scripts PedBE.Md (verbatim: anti.trafo, datcoefInteresting94.csv) applied to the
# columns of pedbe_inputs.csv (written by gen_published_clocks_oracle.py; rows = CpGs, columns = cases).
# Usage: Rscript pedbe_oracle.R datcoefInteresting94.csv pedbe_inputs.csv out.tsv
a <- commandArgs(TRUE)
anti.trafo <- function(x, adult.age = 20) { ifelse(x < 0, (1 + adult.age) * exp(x) - 1, (1 + adult.age) * x + adult.age) }
datClock <- read.csv(a[1])
inp <- read.csv(a[2], row.names = 1, check.names = FALSE)
res <- c()
for (case in colnames(inp)) {
  datM <- t(as.matrix(inp[case]))
  selectCpGsClock <- is.element(dimnames(datM)[[2]], as.character(datClock[, 1][-1]))
  datMethClock0 <- data.frame(datM[, selectCpGsClock, drop = FALSE])
  colnames(datMethClock0) <- colnames(datM)[selectCpGsClock]
  datMethClock <- data.frame(datMethClock0[as.character(datClock[, 1][-1])])
  PedBE_age <- as.numeric(anti.trafo(datClock[1, 2] + as.numeric(as.matrix(datMethClock) %*% as.numeric(datClock[, 2][-1]))))
  res <- c(res, sprintf("pedbe\t%s\t%.17g\tPedBE.Md (kobor-lab)", case, PedBE_age))
}
writeLines(res, a[3])
