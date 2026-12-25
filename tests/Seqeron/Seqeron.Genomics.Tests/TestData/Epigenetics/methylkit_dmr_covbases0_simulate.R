# Oracle for the DEFAULT DmrOptions.MinCpGCount = 0 (EPIGEN-DMR-001, audit R3-A7.4).
# methylKit regionalize.R (al2na/methylKit master): tileMethylCounts(object, win.size = 1000, step.size = 1000, cov.bases = 0, ...) ->
# regionCounts: `sum.dt <- sum.dt[sum.dt$covered >= cov.bases, ]` (covered = number of covered bases of the tile). Tiles exist only where a
# covered base exists, so cov.bases = 0 keeps every tile with >= 1 covered base, including lone-site windows.
# This script applies that rule (tile = floor(pos / win), sums of C, T and covered) -> unite -> two-sided Fisher (R fisher.test) -> BH,
# with every window written (no q / difference cut-off). Run: Rscript methylkit_dmr_covbases0_simulate.R
set.seed(20261226); win <- 100; ntile <- 36
mk_sites <- function(shift) {
  out <- NULL
  for (k in 0:(ntile - 1)) {
    n <- sample(1:3, 1, prob = c(0.45, 0.3, 0.25)); pos <- sort(sample(0:(win - 1), n)) + k * win
    p <- pmin(pmax(0.3 + 0.1 * (k %% 3) + ifelse(k %% 4 == 0, shift, 0), 0.02), 0.98)
    cov <- sample(8:40, n, replace = TRUE)
    out <- rbind(out, data.frame(pos = pos, C = rbinom(n, cov, p), T = 0, cov = cov))
  }
  out$T <- out$cov - out$C; out$cov <- NULL; out
}
s1 <- mk_sites(0); s2 <- mk_sites(0.45)
s2 <- s2[floor(s2$pos / win) != 5, ]                              # a window covered in one sample only is not united
tile_counts <- function(sites, covbases) {
  sites$tile <- floor(sites$pos / win)
  agg <- aggregate(cbind(C, T, n) ~ tile, data = transform(sites, n = 1), FUN = sum)
  agg[agg$n >= covbases, ]
}
t1 <- tile_counts(s1, 0); t2 <- tile_counts(s2, 0)
u <- merge(t1, t2, by = "tile", suffixes = c("1", "2")); u <- u[order(u$tile), ]
u$p <- mapply(function(c1, t1, c2, t2) fisher.test(matrix(c(c1, c2, t1, t2), ncol = 2))$p.value, u$C1, u$T1, u$C2, u$T2)
u$q <- p.adjust(u$p, "BH")
u$diff <- u$C2 / (u$C2 + u$T2) - u$C1 / (u$C1 + u$T1)
f <- function(x) sprintf("%.17g", x)
ext <- t(sapply(u$tile, function(t) { pos <- union(s1$pos[floor(s1$pos / win) == t], s2$pos[floor(s2$pos / win) == t]); c(min(pos), max(pos), length(pos)) }))
sites <- rbind(cbind(sample = 0, s1), cbind(sample = 1, s2))
write.table(sites, "methylkit_dmr_covbases0_sites.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = c("sample", "position", "C", "T"))
write.table(data.frame(start = ext[, 1], end = ext[, 2], cpg = ext[, 3], p = f(u$p), q = f(u$q), diff = f(u$diff)),
            "methylkit_dmr_covbases0_expected.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat(nrow(u), "united windows,", sum(ext[, 3] < 3), "with fewer than 3 sites\n")
