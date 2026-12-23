#!/usr/bin/env Rscript
# B19 CHROM-ANEU-001 oracle for the GC correction of DetectAneuploidy: R stats::lowess applied as in lowess.gc of
# Baslan et al. 2012 (Nat Protoc 7:1024), ln(depth) ~ GC with f = span, times the median depth of the fitted bins.
# Input: 300 bins, chr1 (200, 2 copies), chr2 (60, 3 copies), chr3 (40, 1 copy); GC and depth follow closed formulas, so the
# unit test builds the same numbers. Usage: Rscript aneu_gc_oracle.R
i <- 0:299
gc <- 0.35 + 0.2 * ((i * 37) %% 101) / 100
copies <- rep(c(2, 3, 1), c(200, 60, 40))
bias <- exp(-30 * (gc - 0.43)^2)
noise <- 1 + 0.04 * sin(i * 1.7)
depth <- 15 * copies * bias * noise
depth[i == 150] <- 0
median.depth <- 30
corrected <- function(f) {
  ok <- depth > 0
  o <- order(gc[ok])
  low <- lowess(gc[ok][o], log(depth[ok][o]), f = f, delta = 0)
  fit <- approx(low$x, low$y, gc, ties = "ordered")$y
  out <- depth
  out[ok] <- (depth / exp(fit) * median(depth[ok]))[ok]
  out
}
for (f in c(0.3, 0.05)) {
  z <- corrected(f)
  cat(sprintf("span %.2f  bins with the true copy number: %d corrected, %d raw\n", f,
              sum(round(2 * z / median.depth) == copies), sum(round(2 * depth / median.depth) == copies)))
  for (k in c(0, 7, 99, 150, 200, 230, 260, 299))
    cat(sprintf("  bin %3d gc %.4f raw %.12f corrected log2 %.12f\n", k, gc[k + 1], depth[k + 1], log2(z[k + 1] / median.depth)))
}
