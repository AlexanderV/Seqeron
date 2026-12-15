# R10 F813: real R 4.3.3 dnbinom(x, size = kmercov*j/bias, mu = kmercov*j) (the call of model_functions.R) on a grid incl. bias = 0 (size = Inf, Poisson limit)
# and bias down to 1e-14 (size up to 1e15); JSONL for the C# StatisticsHelper.NegativeBinomialMuPmf test.  Usage: Rscript genomescope_dnbinom_mu_R_oracle.R OUT.jsonl
suppressMessages(library(jsonlite))
g <- expand.grid(x = c(0, 1, 2, 5, 13, 34, 89, 400), kc = c(0.5, 5, 9.7, 40), bias = c(0, 1e-14, 1e-10, 1e-8, 1.4901161193847656e-08, 1e-4, 0.1, 1, 20), j = c(1, 3))
con <- file(commandArgs(TRUE)[1], "w")
for (i in seq_len(nrow(g))) {
  r <- g[i, ]; mu <- r$kc * r$j; size <- mu / r$bias
  writeLines(toJSON(list(x = r$x, kc = r$kc, j = r$j, bias = r$bias, p = dnbinom(r$x, size = size, mu = mu)), auto_unbox = TRUE, digits = NA), con)
}
close(con)
