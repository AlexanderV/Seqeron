# R10-WP2 (A22-3): REAL R nlsLM (minpack.lm 1.2-4) on the GenomeScope 2.0 diploid/haploid NB-mixture, same call shape as nls_peak.R
# (formula x*y ~ x*length*predict, lower/upper bounds, control = list(minFactor = 1e-12, maxiter = 200, factor = 0.1)).
# Model written independently from model_functions.R predict1_1 / predict2_1 (topology 0). Input: JSON from genomescope_nlslm_R_oracle.py.
suppressMessages({library(minpack.lm); library(jsonlite)})
args <- commandArgs(TRUE)
inp <- fromJSON(args[1], simplifyVector = TRUE)
pred <- function(p, x, d, r1, kmercov, bias) {
  nb <- function(j) dnbinom(x, size = kmercov * j / bias, mu = kmercov * j)
  if (p == 1) return((1 - d) * nb(1) + d * nb(2))
  r0 <- 1 - r1; k <- inp$k; s0 <- r0^k; s1 <- 1 - s0
  ((1 - d) * (2 * s1) + d * (2 * s0 * s1 + 2 * s1^2)) * nb(1) + ((1 - d) * s0 + d * s1^2) * nb(2) + d * (2 * s0 * s1) * nb(3) + d * s0^2 * nb(4)
}
x <- inp$x; yt <- x * inp$y; out <- list()
for (i in seq_len(nrow(inp$starts))) {
  s <- inp$starts[i, ]
  if (inp$p == 1) {
    f <- yt ~ x * length * pred(1, x, d, 0, kmercov, bias)
    st <- list(d = s[1], kmercov = s[2], bias = s[3], length = s[4]); lo <- c(0, 0, 0, 0); hi <- c(1, Inf, Inf, Inf)
  } else {
    f <- yt ~ x * length * pred(2, x, d, r1, kmercov, bias)
    st <- list(d = s[1], r1 = s[2], kmercov = s[3], bias = s[4], length = s[5]); lo <- c(0, 1e-5, 0, 0, 0); hi <- c(1, 1, Inf, Inf, Inf)
  }
  m <- try(nlsLM(f, start = st, lower = lo, upper = hi, control = list(minFactor = 1e-12, maxiter = 200, factor = 0.1)), silent = TRUE)
  if (inherits(m, "try-error")) { out[[i]] <- list(ok = FALSE); next }
  out[[i]] <- list(ok = TRUE, par = as.numeric(coef(m)), dev = deviance(m), info = m$convInfo$stopCode, iter = m$convInfo$finIter)
}
cat(toJSON(out, auto_unbox = TRUE, digits = NA))
