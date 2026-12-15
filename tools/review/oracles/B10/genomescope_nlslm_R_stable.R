# R10 F813 (real R nlsLM, minpack.lm 1.2-4): per start vector the GenomeScope diploid NB-mixture fit (same call shape as nls_peak.R) plus 3 re-runs from the start perturbed by 1e-13 relative, so a start whose result is itself not reproducible (ill-conditioned lmdif trajectory) is detected. Input JSON from genomescope_lowcov_nlslm_R_oracle.py.
# per start: base nlsLM + 3 perturbed (1e-13 rel) runs; JSON out: list of {ok, par, dev, info, iter, spread}
suppressMessages({library(minpack.lm); library(jsonlite)})
inp <- fromJSON(commandArgs(TRUE)[1], simplifyVector = TRUE)
pred <- function(x, d, r1, kmercov, bias) {
  nb <- function(j) dnbinom(x, size = kmercov * j / bias, mu = kmercov * j)
  r0 <- 1 - r1; k <- inp$k; s0 <- r0^k; s1 <- 1 - s0
  ((1 - d) * (2 * s1) + d * (2 * s0 * s1 + 2 * s1^2)) * nb(1) + ((1 - d) * s0 + d * s1^2) * nb(2) + d * (2 * s0 * s1) * nb(3) + d * s0^2 * nb(4)
}
x <- inp$x; yt <- x * inp$y; out <- list(); set.seed(7)
run <- function(s) {
  f <- yt ~ x * length * pred(x, d, r1, kmercov, bias)
  m <- try(nlsLM(f, start = list(d = s[1], r1 = s[2], kmercov = s[3], bias = s[4], length = s[5]), lower = c(0, 1e-5, 0, 0, 0), upper = c(1, 1, Inf, Inf, Inf), control = list(minFactor = 1e-12, maxiter = 200, factor = 0.1)), silent = TRUE)
  if (inherits(m, "try-error")) return(NULL)
  list(par = as.numeric(coef(m)), dev = deviance(m), info = m$convInfo$stopCode, iter = m$convInfo$finIter)
}
for (i in seq_len(nrow(inp$starts))) {
  s <- inp$starts[i, ]; b <- run(s)
  if (is.null(b)) { out[[i]] <- list(ok = FALSE); next }
  devs <- sapply(1:3, function(r) { q <- run(s * (1 + 1e-13 * rnorm(5))); if (is.null(q)) NA else q$dev })
  out[[i]] <- list(ok = TRUE, par = b$par, dev = b$dev, info = b$info, iter = b$iter, spread = max(abs(devs - b$dev) / b$dev, na.rm = TRUE), nfail = sum(is.na(devs)))
}
cat(toJSON(out, auto_unbox = TRUE, digits = NA))
