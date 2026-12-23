# Oracle for StatisticsHelper.MinimizeLbfgsb: R optim(method = "L-BFGS-B") on random least-squares problems whose optimum often lies on bounds.
# usage: Rscript lbfgsb_oracle.R <seed> <n> <lower> <upper> <maxit> <A.tsv out: rows A|b|start> ; prints value, evaluations, parameters
a <- commandArgs(TRUE); set.seed(as.integer(a[1])); n <- as.integer(a[2]); lo <- as.numeric(a[3]); up <- as.numeric(a[4]); options(digits = 17)
A <- matrix(rnorm(2 * n * n), 2 * n); b <- rnorm(2 * n, sd = 5); s <- runif(n, lo, up); s[1] <- lo; s[2] <- up
write.table(format(rbind(cbind(A, b), c(s, 0)), digits = 17), a[6], sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
f <- function(x) { r <- as.vector(A %*% x) - b; sum(log(1 + r^2)) }
g <- function(x) { r <- as.vector(A %*% x) - b; as.vector(t(A) %*% (2 * r / (1 + r^2))) }
o <- optim(s, f, g, method = "L-BFGS-B", lower = lo, upper = up, control = list(maxit = as.integer(a[5])))
cat(sprintf("%.17g", c(o$value, o$counts[1], o$par)), sep = "\t"); cat("\n")
