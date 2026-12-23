# Origin of the numerical constants of the moderated t-test and of LOWESS that are not in the papers. R and limma are only
# run; the constants are solved from their output, their GPL source is not read.   Rscript stats_constants_oracle.R
suppressMessages(suppressWarnings(library(limma)))

# limma::fitFDist raises small variances to a floor. The mean of e = ln s2 - digamma(d/2) + ln(d/2) follows from the reported
# prior, so the value used in place of the zeros can be solved for.
floor.of <- function(x, d) {
  f <- suppressWarnings(fitFDist(x, d))
  mean.e <- log(f$scale) - digamma(f$df2 / 2) + log(f$df2 / 2)
  exp((length(x) * (mean.e - log(d / 2) + digamma(d / 2)) - sum(log(x[x > 0]))) / sum(x == 0))
}
set.seed(1)
for (s in 1:4) { x <- c(0, 10^s * rchisq(20 + s, 4) / 4); cat("floor / median variance:", floor.of(x, 4) / median(x), "\n") }
cat("floor when the median variance is 0:", floor.of(c(rep(0, 6), 1, 2, 3), 4), "\n")
m <- rbind(c(1, 2, 3, 4, 5, 6), c(5, 6.1, 7.2, 6, 7.1, 8.2), c(2, 2.9, 3.8, 2.5, 3.4, 4.3))
f <- eBayes(lmFit(m, cbind(1, rep(0:1, each = 3))))
cat("total df with an infinite prior df:", f$df.total, " sum of the residual df:", sum(f$df.residual), "\n")

x <- c(1, 1.1, 0.9, 1.05); d <- c(4, 2, 6, 3) # hardly any variation: infinite prior df
cat("prior variance with an infinite prior df:", fitFDist(x, d)$scale, " mean:", mean(x), " pooled:", sum(x * d) / sum(d),
    " exp(mean e):", exp(mean(log(x) - digamma(d / 2) + log(d / 2))), "\n")

# stats::lowess: number of neighbours floor(f n + guard), and the smallest scale (6 median|r| / mean|r|) that is still refitted.
bisect <- function(lo, hi, below) { for (i in 1:80) { m <- sqrt(lo * hi); if (below(m)) lo <- m else hi <- m }; lo }
set.seed(2); x <- 1:20; y <- rnorm(20)
cat("neighbour count guard:", bisect(1e-12, 1e-2, function(g) identical(lowess(x, y, (10 - g) / 20, 0, 0)$y, lowess(x, y, .5, 0, 0)$y)), "\n")
x <- 1:40; e <- rnorm(40)
data <- function(d) { y <- d * e; y[20] <- 1e3; y }
d <- bisect(1e-16, 10, function(d) identical(lowess(x, data(d), .3, 0, 0)$y, lowess(x, data(d), .3, 1, 0)$y))
r <- abs(data(d) - lowess(x, data(d), .3, 0, 0)$y); cat("refit stops below 6 median / mean:", 6 * median(r) / mean(r), "\n")
