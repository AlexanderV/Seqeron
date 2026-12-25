# Oracle for DmrOptions.MinCoverage/LowCoveragePercentile/HighCoverage/HighCoveragePercentile/CoverageNormalization and the public
# FilterByCoverage / NormalizeCoverage (EPIGEN-DMR-001, audit R3-A6).
# methylKit 1.40.0 (Bioconductor release tarball methylKit_1.40.0.tar.gz) is not installed here (its Bioconductor dependency tree is not
# available offline), so the three function bodies are transcribed LINE FOR LINE from the package source and run on data.frames in R 4.3.3
# (the same column names numCs/numTs/coverage as getData(methylRaw)):
#   filterByCoverage,methylRaw  (R/backbone.R L1085-1110): lo.perc/hi.perc override lo.count/hi.count via quantile(data$coverage, perc/100)
#                               (type 7); keep coverage >= lo.count and coverage < hi.count.
#   normalizeCoverage,methylRawList (R/normalizeCoverage.R): sc.fac = max(x)/x; coverage = round(sc.fac*coverage);
#                               numCs = round(coverage*fCs); numTs = round(coverage*fTs); fCs = numCs/old coverage.
#   tileMethylCounts/unite/calculateDiffMeth as in methylkit_dmr_covbases0_simulate.R (tile = floor(pos/win), sums of numCs, numTs; Fisher; BH).
# Run: Rscript methylkit_coverage_simulate.R
set.seed(20261227)
mk <- function(n, meancov, pc) {
  pos <- sort(sample(0:3999, n)); cov <- pmax(1, rnbinom(n, mu = meancov, size = 2)); cov[sample(n, 3)] <- cov[sample(n, 3)] + 200  # PCR-like tail
  C <- rbinom(n, cov, pmin(pmax(pc + 0.25 * sin(pos / 300), 0.02), 0.98))
  data.frame(position = pos, numCs = C, numTs = cov - C, coverage = cov)
}
S <- list(mk(300, 14, 0.45), mk(260, 30, 0.55), mk(320, 7, 0.40))
# tie group: scale 1.5, coverage 2 -> 3, C 1 -> round(1.5) = 2 and T -> 2 (numCs' + numTs' = 4 != coverage' = 3)
tie <- list(data.frame(position = 0:5, numCs = c(1, 1, 0, 2, 1, 1), numTs = c(1, 1, 2, 0, 1, 1), coverage = 2),
            data.frame(position = 0:5, numCs = c(2, 1, 0, 3, 1, 3), numTs = c(1, 2, 3, 0, 2, 0), coverage = 3))

filterByCoverage <- function(data, lo.count = NULL, lo.perc = NULL, hi.count = NULL, hi.perc = NULL) {   # backbone.R L1085-1110
  if (is.null(lo.count) & is.null(lo.perc) & is.null(hi.count) & is.null(hi.perc)) return(data)
  if (is.numeric(lo.count)) { lo.count = lo.count }
  if (is.numeric(lo.perc)) { lo.count = quantile(data$coverage, lo.perc / 100) }
  if (is.numeric(hi.count)) { hi.count = hi.count }
  if (is.numeric(hi.perc)) { hi.count = quantile(data$coverage, hi.perc / 100) }
  if (is.numeric(lo.count)) { data = data[data$coverage >= lo.count, ] }
  if (is.numeric(hi.count)) { data = data[data$coverage < hi.count, ] }
  data
}
normalizeCoverage <- function(obj, method) {                                                             # normalizeCoverage.R
  if (method == "median") { x = sapply(obj, function(x) median(x$coverage)) }
  else if (method == "mean") { x = sapply(obj, function(x) mean(x$coverage)) }
  sc.fac = max(x) / x
  for (i in 1:length(obj)) {
    all.cov = obj[[i]]$coverage
    fCs = obj[[i]]$numCs / all.cov
    fTs = obj[[i]]$numTs / all.cov
    obj[[i]]$coverage = round(sc.fac[i] * obj[[i]]$coverage)
    obj[[i]]$numCs = round(obj[[i]]$coverage * fCs)
    obj[[i]]$numTs = round(obj[[i]]$coverage * fTs)
  }
  obj
}
sites <- rbind(do.call(rbind, lapply(0:2, function(i) cbind(sample = i, S[[i + 1]][, c("position", "numCs", "numTs")]))),
               do.call(rbind, lapply(0:1, function(i) cbind(sample = 3 + i, tie[[i + 1]][, c("position", "numCs", "numTs")]))))
write.table(sites, "methylkit_coverage_sites.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = c("sample", "position", "C", "T"))
out <- function(d, id, i) if (nrow(d)) cbind(config = id, sample = i, d[, c("position", "numCs", "numTs", "coverage")]) else NULL

cfg <- list(lo10 = list(lo.count = 10), lop20 = list(lo.perc = 20), hi60 = list(hi.count = 60), hip99 = list(hi.perc = 99),
            perc_over_count = list(lo.count = 5, lo.perc = 30, hi.count = 20, hi.perc = 95),
            band = list(lo.perc = 10, hi.perc = 90), hip999 = list(hi.perc = 99.9), none = list())
fil <- do.call(rbind, lapply(names(cfg), function(id) do.call(rbind, lapply(0:2, function(i) {
  out(do.call(filterByCoverage, c(list(data = S[[i + 1]]), cfg[[id]])), id, i) }))))
f <- function(x) sprintf("%.17g", x)
write.table(fil, "methylkit_coverage_filter_expected.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = c("config", "sample", "position", "C", "T", "coverage"))

nor <- do.call(rbind, lapply(c("median", "mean"), function(m) rbind(
  do.call(rbind, lapply(0:2, function(i) out(normalizeCoverage(S, m)[[i + 1]], paste0("main_", m), i))),
  do.call(rbind, lapply(0:1, function(i) out(normalizeCoverage(tie, m)[[i + 1]], paste0("tie_", m), 3 + i))))))
write.table(nor, "methylkit_coverage_normalize_expected.tsv", sep = "\t", quote = FALSE, row.names = FALSE, col.names = c("config", "sample", "position", "C", "T", "coverage"))

# end to end, samples 0 (control) vs 1 (treatment): filter(lo.count = 8, hi.perc = 99) -> normalize(median) -> tile(win 100) -> unite -> Fisher -> BH
win <- 100
tiles <- function(d) { d$tile <- floor(d$position / win); d$n <- 1
  aggregate(cbind(numCs, numTs, n) ~ tile, data = d, FUN = sum) }
for (m in c("median", "mean")) {
  P <- lapply(1:2, function(i) filterByCoverage(S[[i]], lo.count = 8, hi.perc = 99))
  P <- normalizeCoverage(P, m)
  u <- merge(tiles(P[[1]]), tiles(P[[2]]), by = "tile", suffixes = c("1", "2")); u <- u[order(u$tile), ]
  u$p <- mapply(function(c1, t1, c2, t2) fisher.test(matrix(c(c1, c2, t1, t2), ncol = 2))$p.value, u$numCs1, u$numTs1, u$numCs2, u$numTs2)
  u$q <- p.adjust(u$p, "BH"); u$diff <- u$numCs2 / (u$numCs2 + u$numTs2) - u$numCs1 / (u$numCs1 + u$numTs1)
  ext <- t(sapply(u$tile, function(t) { pos <- union(P[[1]]$position[floor(P[[1]]$position / win) == t], P[[2]]$position[floor(P[[2]]$position / win) == t]); c(min(pos), max(pos), length(pos)) }))
  write.table(data.frame(start = ext[, 1], end = ext[, 2], cpg = ext[, 3], p = f(u$p), q = f(u$q), diff = f(u$diff)),
              paste0("methylkit_coverage_dmr_", m, "_expected.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(m, nrow(u), "united windows\n")
}
cat(nrow(fil), "filter rows,", nrow(nor), "normalize rows\n")
