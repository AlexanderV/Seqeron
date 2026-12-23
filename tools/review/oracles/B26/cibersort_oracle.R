# IMMUNE-NUSVR-001 oracle: CIBERSORT with the real e1071 / libsvm nu-SVR (and preprocessCore quantile normalisation).
#
# An independent re-expression of the published CIBERSORT algorithm (Newman et al. 2015, Nat Methods 12:453, Methods;
# the behaviour of CIBERSORT.R v1.04 as mirrored in the IOBR package and in tidy re-implementations), NOT a copy of
# the Stanford script (non-commercial licence; the original is only read from a scratch directory during review).
#
#   Y  <- sort rows by gene name; if max(Y) < 50: Y <- 2^Y ; if QN: Y <- normalize.quantiles(Y)
#   Ymedian <- max(median(Y), 1) ; intersect genes of X and Y (both sorted by name)
#   X  <- (X - mean(X)) / sd(as.vector(X))                       # ONE global mean / sample sd for the whole matrix
#   per sample: y <- (y - mean(y)) / sd(y);  for nu in {.25,.5,.75}: m <- e1071::svm(X, y, type="nu-regression",
#   kernel="linear", nu=nu, scale=FALSE) (cost 1, tolerance 0.001, shrinking);  q <- t(m$coefs) %*% m$SV;
#   q[q<0] <- 0; w <- q/sum(q); rmse <- sqrt(mean((X %*% w - y)^2)); r <- cor(X %*% w, y); keep the lowest rmse.
#   p-value: null correlations of `perm` random mixtures (n_genes values drawn without replacement from all values of Y):
#   p <- 1 - which.min(abs(nulldist - r)) / length(nulldist)    (nulldist sorted)
#   absolute "sig.score": w <- w * median(y_raw) / Ymedian ; "no.sumto1": w <- q ; absolute score = sum(w)
#
# usage: LC_ALL=C Rscript cibersort_oracle.R SIG.tsv MIX.tsv OUT.tsv PERM SEED QN(0|1) ABS(none|sig.score|no.sumto1) [ANTILOG(1|0), default 1] [NUS, default 0.25,0.5,0.75]
#   ANTILOG=0 skips the "max < 50 => 2^Y" step (the library method DeconvoluteImmuneCellsNuSvr = CoreAlg only: no log detection, no QN).
# SIG.tsv / MIX.tsv: tab-separated, first column = gene symbol, header row = column names.
suppressMessages({ library(e1071); library(preprocessCore) })
args <- commandArgs(trailingOnly = TRUE)
sigFile <- args[1]; mixFile <- args[2]; outFile <- args[3]
perm <- as.integer(args[4]); seed <- as.integer(args[5]); qn <- as.integer(args[6]) == 1; absMode <- args[7]
antilog <- if (length(args) >= 8) as.integer(args[8]) == 1 else TRUE
nus <- if (length(args) >= 9) as.numeric(strsplit(args[9], ",")[[1]]) else c(0.25, 0.5, 0.75)

X <- data.matrix(read.delim(sigFile, row.names = 1, check.names = FALSE))
Y <- data.matrix(read.delim(mixFile, row.names = 1, check.names = FALSE))
X <- X[order(rownames(X)), , drop = FALSE]
Y <- Y[order(rownames(Y)), , drop = FALSE]
if (antilog && max(Y) < 50) Y <- 2^Y
if (qn) { cn <- colnames(Y); rn <- rownames(Y); Y <- matrix(normalize.quantiles(Y), nrow(Y), ncol(Y), dimnames = list(rn, cn)) }
Ymedian <- max(median(Y), 1)
Y <- Y[rownames(Y) %in% rownames(X), , drop = FALSE]
X <- X[rownames(X) %in% rownames(Y), , drop = FALSE]
X <- (X - mean(X)) / sd(as.vector(X))

coreAlg <- function(X, y) {
  fits <- lapply(nus, function(nu) svm(X, y, type = "nu-regression", kernel = "linear", nu = nu, scale = FALSE))
  rmse <- numeric(length(nus)); r <- numeric(length(nus))
  for (t in seq_along(nus)) {
    q <- t(fits[[t]]$coefs) %*% fits[[t]]$SV; q[q < 0] <- 0; w <- q / sum(q)
    k <- as.vector(X %*% t(w))
    rmse[t] <- sqrt(mean((k - y)^2)); r[t] <- cor(k, y)
  }
  best <- which.min(rmse)
  q <- t(fits[[best]]$coefs) %*% fits[[best]]$SV; q[q < 0] <- 0
  list(q = q, nu = nus[best], rmse = rmse[best], r = r[best])
}

nulldist <- NULL
if (perm > 0) {
  set.seed(seed)
  pool <- as.numeric(Y)          # column-major: all genes of sample 1, then sample 2 ...
  d <- numeric(perm)
  for (i in 1:perm) {
    yr <- pool[sample(length(pool), nrow(X))]
    yr <- (yr - mean(yr)) / sd(yr)
    d[i] <- coreAlg(X, yr)$r
  }
  nulldist <- sort(d)
}

res <- NULL
for (j in seq_len(ncol(Y))) {
  yraw <- Y[, j]
  y <- (yraw - mean(yraw)) / sd(yraw)
  cr <- coreAlg(X, y)
  w <- if (absMode == "no.sumto1") cr$q else cr$q / sum(cr$q)
  if (absMode == "sig.score") w <- w * median(yraw) / Ymedian
  p <- if (perm > 0) 1 - which.min(abs(nulldist - cr$r)) / length(nulldist) else 9999
  res <- rbind(res, c(w, p, cr$r, cr$rmse, cr$nu, sum(w)))
}
rownames(res) <- colnames(Y)
colnames(res) <- c(colnames(X), "P-value", "Correlation", "RMSE", "BestNu", "Sum")
write.table(format(res, digits = 17, scientific = TRUE), outFile, sep = "\t", quote = FALSE, col.names = NA)
