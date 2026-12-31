# R6-A6: oracle of the methylKit QC functions: percMethylation, getCorrelation, clusterSamples, PCASamples, diffMethPerChr.
# Runs the real Bioconductor package methylKit 1.28.0 (R 4.3.3, data.table 1.14.10 in a private library; methylKit 1.40.0 needs R 4.6) and
# writes TestData/Epigenetics/methylkit_qc_oracle.tsv (data + every expected result, full precision).
# Usage: Rscript methylkit_qc_oracle.R <out.tsv>
.libPaths(c(Sys.getenv("MK_LIB", .libPaths()[1]), .libPaths())); suppressMessages(library(methylKit))
out <- commandArgs(TRUE)[1]
con <- file(out, "w")
emit <- function(...) writeLines(paste(c(...), collapse = "\t"), con)
f <- function(x) formatC(x, digits = 17, format = "g")
set.seed(20261230)
nS <- 6; chrs <- c("chr1", "chr2", "chr10", "chrX", "chrM"); per <- c(180, 150, 120, 90, 60)
pos <- lapply(per, function(n) sort(sample(1000:900000, n)))
mkraw <- function(id, shift) {
  d <- do.call(rbind, lapply(seq_along(chrs), function(i) {
    st <- pos[[i]]
    cov <- rpois(per[i], 25) + 3
    p <- pmin(pmax(rbeta(per[i], 0.6, 0.6) + ifelse(i == 2 && shift, 0.25 * (runif(per[i]) < 0.3), 0) , 0.01), 0.99)
    data.frame(chr = chrs[i], start = st, end = st, strand = "+", coverage = cov, numCs = rbinom(per[i], cov, p), stringsAsFactors = FALSE)
  }))
  d$numTs <- d$coverage - d$numCs
  new("methylRaw", d, sample.id = id, assembly = "hgX", context = "CpG", resolution = "base")
}
ids <- paste0("S", 1:nS)
lst <- new("methylRawList", lapply(1:nS, function(i) mkraw(ids[i], i > 3)), treatment = c(0, 0, 0, 1, 1, 1))
# drop random sites per sample so that unite(min.per.group) leaves NA rows
lst2 <- new("methylRawList", lapply(1:nS, function(i) { x <- lst[[i]]; keep <- runif(nrow(x)) > 0.12; x[keep, ] }), treatment = lst@treatment)
meth <- unite(lst2, min.per.group = 2L)
d <- getData(meth)
emit("samples", paste(meth@sample.ids, collapse = ","))
for (r in seq_len(nrow(d))) {
  v <- unlist(d[r, ])
  emit("site", d$chr[r], d$start[r], d$end[r], d$strand[r],
       paste(sapply(seq_len(nS), function(i) paste(ifelse(is.na(d[r, meth@numCs.index[i]]), "NA", d[r, meth@numCs.index[i]]),
                                                     ifelse(is.na(d[r, meth@numTs.index[i]]), "NA", d[r, meth@numTs.index[i]]), sep = "/")), collapse = ","))
}
pm <- percMethylation(meth, rowids = TRUE)
for (r in seq_len(nrow(pm))) emit("perc", rownames(pm)[r], paste(ifelse(is.na(pm[r, ]), "NA", f(pm[r, ])), collapse = ","))
# complete data for the rest (unite(destrand=FALSE) rows without NA are used by clusterSamples; the functions drop NA rows themselves)
for (m in c("pearson", "kendall", "spearman")) {
  txt <- capture.output(getCorrelation(meth, method = m, plot = FALSE))
  cm <- cor({x <- getData(meth)[, meth@numCs.index] / (getData(meth)[, meth@numCs.index] + getData(meth)[, meth@numTs.index]); x}, method = m, use = "na.or.complete")
  printed <- as.matrix(read.table(text = txt[-1], row.names = 1))
  stopifnot(max(abs(printed - cm)) < 1e-5)   # the function prints cor(...) with 7 digits
  for (i in 1:nS) emit("cor", m, i, paste(f(cm[i, ]), collapse = ","))
}
dists <- c("correlation", "euclidean", "maximum", "manhattan", "canberra", "binary", "minkowski")
meths <- c("ward", "ward.D2", "single", "complete", "average", "mcquitty", "median", "centroid")
emitTree <- function(tag, hc) emit("hclust", tag, paste(c(hc$merge[, 1]), collapse = ","), paste(c(hc$merge[, 2]), collapse = ","), paste(f(hc$height), collapse = ","), paste(hc$order, collapse = ","))
for (di in dists) for (me in meths) {
  hc <- clusterSamples(meth, dist = di, method = me, sd.filter = TRUE, sd.threshold = 0.5, filterByQuantile = TRUE, plot = FALSE)
  emitTree(paste(di, me, "q0.5", sep = "|"), hc)
}
for (v in list(c("FALSE", 0.5, "TRUE"), c("TRUE", 0.9, "TRUE"), c("TRUE", 0.2, "FALSE"))) {
  for (di in c("correlation", "euclidean")) for (me in c("ward", "average", "complete")) {
    hc <- clusterSamples(meth, dist = di, method = me, sd.filter = as.logical(v[1]), sd.threshold = as.numeric(v[2]), filterByQuantile = as.logical(v[3]), plot = FALSE)
    emitTree(paste(di, me, paste(v, collapse = "_"), sep = "|"), hc)
  }
}
# euclidean distances of the scaled matrix (the dist vector itself), for the dist kernels
mat <- d[rowSums(is.na(d)) == 0, ]; fr <- mat[, meth@numCs.index] / (mat[, meth@numCs.index] + mat[, meth@numTs.index])
sds <- apply(as.matrix(fr), 1, sd); fr <- fr[sds > quantile(sds, 0.5), ]
for (di in dists[-1]) emit("dist", di, paste(f(as.vector(dist(scale(t(fr)), method = di))), collapse = ","))
emit("dist", "correlation", paste(f(as.vector(as.dist(1 - abs(cor(as.matrix(fr)))))), collapse = ","))
for (cfg in list(c(TRUE, TRUE, TRUE), c(TRUE, TRUE, FALSE), c(FALSE, TRUE, TRUE), c(TRUE, FALSE, TRUE), c(TRUE, TRUE, TRUE))) {
  tr <- cfg[3]
  p <- PCASamples(meth, screeplot = FALSE, scale = cfg[1], center = cfg[2], transpose = tr, sd.filter = TRUE, sd.threshold = 0.5, filterByQuantile = TRUE, obj.return = TRUE)
  tag <- paste(c("scale", "center", "transpose")[1:3], cfg, sep = "=", collapse = ",")
  emit("pca", tag, "sdev", paste(f(p$sdev), collapse = ","))
  for (k in 1:3) emit("pca", tag, paste0("rot", k), paste(f(p$rotation[, k]), collapse = ","))
  for (k in 1:3) emit("pca", tag, paste0("x", k), paste(f(p$x[, k]), collapse = ","))
  emit("pca", tag, "importance", paste(f(p$sdev^2 / sum(p$sdev^2)), collapse = ","), paste(f(cumsum(p$sdev^2) / sum(p$sdev^2)), collapse = ","))
}
# methylDiff and diffMethPerChr
myDiff <- calculateDiffMeth(meth, overdispersion = "none", test = "Chisq", mc.cores = 1)
dd <- getData(myDiff)
for (r in seq_len(nrow(dd))) emit("diff", dd$chr[r], dd$start[r], dd$end[r], dd$strand[r], f(dd$pvalue[r]), f(dd$qvalue[r]), f(dd$meth.diff[r]))
for (cfg in list(c(0.01, 25, FALSE), c(0.05, 10, FALSE), c(0.5, 5, FALSE), c(0.001, 40, FALSE), c(0.001, 40, TRUE))) {
  r <- diffMethPerChr(myDiff, plot = FALSE, qvalue.cutoff = cfg[1], meth.cutoff = cfg[2], keep.empty.chrom = as.logical(cfg[3]))
  emit("perchr", cfg[1], cfg[2], cfg[3], "all", paste(unlist(r$diffMeth.all), collapse = ","))
  pc <- r$diffMeth.per.chr
  for (i in seq_len(nrow(pc))) emit("perchr", cfg[1], cfg[2], cfg[3], as.character(pc$chr[i]), paste(unlist(pc[i, -1]), collapse = ","))
}
close(con)
