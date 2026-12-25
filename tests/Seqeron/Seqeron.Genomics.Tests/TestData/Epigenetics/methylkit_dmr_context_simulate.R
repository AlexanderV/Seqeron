# Oracle for DmrOptions.Context (EPIGEN-DMR-001, audit R2-A9).
# methylKit methRead(context = "CpG"/"CHG"/"CHH"/"none") keeps only the rows of the requested context; tileMethylCounts ->
# unite -> calculateDiffMeth(Fisher, BH) -> getMethylDiff then run on that single-context object.
# Needs mk_funcs.R = methylKit 1.40.0 p.adjusted / SLIMfunc / QValuesfun / fast.fisher copied unmodified from R/diffMeth.R
# (the file the other methylkit_dmr_* oracles were produced with). Run: Rscript methylkit_dmr_context_simulate.R
source("mk_funcs.R")
tile_counts <- function(sites, win, covbases) {
  sites$tile <- floor(sites$pos / win)
  agg <- aggregate(cbind(C, T, n) ~ tile, data = transform(sites, n = 1), FUN = sum)
  agg[agg$n >= covbases, ]
}
mk_dmr <- function(s1, s2, win, covbases, adjust = "SLIM") {
  t1 <- tile_counts(s1, win, covbases); t2 <- tile_counts(s2, win, covbases)
  u <- merge(t1, t2, by = "tile", suffixes = c("1", "2")); u <- u[order(u$tile), ]
  u$p <- mapply(function(c1, t1, c2, t2) fast.fisher(matrix(as.numeric(c(c1, c2, t1, t2)), ncol = 2), conf.int = FALSE)$p.value,
                u$C1, u$T1, u$C2, u$T2)
  u$q <- p.adjusted(u$p, adjust)
  u$diff <- u$C2 / (u$C2 + u$T2) - u$C1 / (u$C1 + u$T1)
  u
}
f <- function(x) sprintf("%.17g", x)
set.seed(20261225); win <- 100; ntile <- 40
mk_sites <- function(shift, base0) {
  out <- NULL
  for (k in 0:(ntile - 1)) {
    n <- sample(3:5, 1); pos <- sort(sample(0:(win - 1), n)) + k * win
    p <- pmin(pmax(base0 + 0.1 * (k %% 3) + ifelse(k %% 4 == 0, shift, 0), 0.02), 0.98)
    cov <- sample(8:40, n, replace = TRUE)
    out <- rbind(out, data.frame(pos = pos, C = rbinom(n, cov, p), T = 0, cov = cov))
  }
  out$T <- out$cov - out$C; out$cov <- NULL; out
}
sites <- NULL; expd <- NULL
for (ctx in c("CpG", "CHG", "CHH")) {
  shift <- c(CpG = 0.45, CHG = -0.15, CHH = 0.3)[ctx]; base0 <- c(CpG = 0.3, CHG = 0.5, CHH = 0.15)[ctx]
  s1 <- mk_sites(0, base0); s2 <- mk_sites(shift, base0); s2 <- s2[floor(s2$pos / win) != 7, ]
  sites <- rbind(sites, cbind(context = ctx, sample = 0, s1), cbind(context = ctx, sample = 1, s2))
  r <- mk_dmr(s1, s2, win, 3, adjust = "BH")  # BH: SLIM flips on 1e-13 p-value differences (ties), see F-entry
  ext <- t(sapply(r$tile, function(t) { pos <- union(s1$pos[floor(s1$pos / win) == t], s2$pos[floor(s2$pos / win) == t]); c(min(pos), max(pos), length(pos)) }))
  expd <- rbind(expd, data.frame(context = ctx, start = ext[, 1], end = ext[, 2], cpg = ext[, 3], p = f(r$p), q = f(r$q), diff = f(r$diff)))
}
write.table(sites, "methylkit_dmr_context_sites.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = c("context", "sample", "position", "C", "T"))
write.table(expd, "methylkit_dmr_context_expected.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
