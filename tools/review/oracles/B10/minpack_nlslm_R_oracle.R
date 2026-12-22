# R10-WP2 (A22-3): real R minpack.lm::nlsLM (1.2-4, apt r-cran-minpack.lm) on small bounded / unbounded problems -> JSONL for the C# MinpackLeastSquares test.
# Usage: Rscript minpack_nlslm_R_oracle.R OUT.jsonl   (own code; no downloaded source is run)
suppressMessages({library(minpack.lm); library(jsonlite)})
set.seed(20261215)
kinds <- list(
  exp = list(f = function(t, p) p[1] * exp(-p[2] * t) + p[3], truth = c(5, 0.7, 1), x0 = list(c(1, 0.1, 0), c(8, 2, 3)), lo = c(0, 0, 0), hi = c(Inf, Inf, Inf)),
  mm = list(f = function(t, p) p[1] * t / (p[2] + t), truth = c(10, 2.5), x0 = list(c(1, 1), c(20, 8)), lo = c(0, 0), hi = c(Inf, Inf)),
  logistic = list(f = function(t, p) p[1] / (1 + exp(-(t - p[2]) / p[3])), truth = c(3, 5, 1.2), x0 = list(c(1, 3, 1), c(5, 8, 3)), lo = c(0, 0, 0.05), hi = c(Inf, Inf, Inf)),
  gauss = list(f = function(t, p) p[1] * exp(-(t - p[2])^2 / (2 * p[3]^2)) + p[4], truth = c(4, 5, 1.5, 0.5), x0 = list(c(2, 4, 1, 0), c(6, 6, 2.5, 1)), lo = c(0, 0, 0.1, 0), hi = c(Inf, Inf, Inf, Inf))
)
out <- file(commandArgs(TRUE)[1], "w")
id <- 0
for (kn in names(kinds)) {
  K <- kinds[[kn]]
  t <- seq(0.25, 10, length.out = 40)
  y <- K$f(t, K$truth) + rnorm(length(t), sd = 0.05)
  for (variant in c("free", "bound-active", "maxiter5")) {
    for (xi in seq_along(K$x0)) {
      x0 <- K$x0[[xi]]; lo <- K$lo; hi <- K$hi
      ctl <- list(maxiter = 200, factor = 0.1)
      if (variant == "bound-active") { hi <- ifelse(is.finite(hi), hi, K$truth * 0.8); lo <- lo }   # upper bound below the optimum: active
      if (variant == "maxiter5") ctl <- list(maxiter = 5, factor = 0.1)
      fm <- function(p) K$f(t, p)
      res <- function(p) y - fm(p)
      r <- try(nls.lm(par = x0, fn = res, lower = lo, upper = hi, control = nls.lm.control(maxiter = ctl$maxiter, factor = ctl$factor)), silent = TRUE)
      if (inherits(r, "try-error")) next
      id <- id + 1
      rec <- list(name = sprintf("%s-%s-%d", kn, variant, xi), kind = kn, t = t, y = y, x0 = x0,
                  lower = ifelse(is.finite(lo), lo, NA), upper = ifelse(is.finite(hi), hi, NA), factor = ctl$factor, maxiter = ctl$maxiter,
                  par = as.numeric(r$par), deviance = r$deviance, info = r$info, niter = r$niter, rsstrace_n = length(r$rsstrace))
      writeLines(toJSON(rec, auto_unbox = TRUE, digits = NA, na = "null"), out)
    }
  }
}
close(out); cat(id, "problems\n")
