# IMMUNE-NUSVR-001 oracle for the LibSvmNuSvr unit tests: e1071::svm(type = "nu-regression", kernel = "linear", cost = 1,
# tolerance = 0.001, shrinking = TRUE or FALSE, scale = FALSE) on a 14 x 3 problem whose entries are exact binary fractions, so that R and C#
# start from bit-identical doubles. Prints X, y and, per (nu, shrinking), the full-length coefficient vector (alpha_i - alpha_i*; zero for
# non-support vectors; model$coefs is indexed by model$index) and rho.
#   usage: LC_ALL=C Rscript libsvm_small_oracle.R
suppressMessages(library(e1071))
n <- 14; p <- 3
X <- matrix(0, n, p)
for (i in 1:n) for (j in 1:p) X[i, j] <- ((i * 7 + j * 13 + i * j * 3) %% 17) / 4
y <- ((1:n * 5 + 3) %% 11) / 2 + X[, 1] * 0.5 - X[, 3] * 0.25
cat("X (row-major):", sprintf("%.17g", as.vector(t(X))), "\n")
cat("y:", sprintf("%.17g", y), "\n")
for (cfg in list(c(0.25, 1), c(0.5, 1), c(0.75, 1), c(0.25, 0), c(0.75, 0))) {      # (nu, shrinking)
  nu <- cfg[1]
  m <- svm(X, y, type = "nu-regression", kernel = "linear", nu = nu, scale = FALSE, shrinking = cfg[2] == 1)
  full <- numeric(n); full[m$index] <- m$coefs
  cat(sprintf("nu=%g shrinking=%d rho=%.17g\n", nu, cfg[2], m$rho))
  cat("coef:", sprintf("%.17g", full), "\n")
  cat("w:", sprintf("%.17g", as.vector(t(m$coefs) %*% m$SV)), "\n")
}
