# R6-A6.3: oracle rows of methylKit methSeg / methSeg2bed (real methylKit 1.28.0 with fastseg 1.48.0, mclust 6.1.4, rtracklayer, R 4.3.3), unmodified.
# Usage: MK_LIB=<private library with methylKit + data.table 1.14.x> Rscript methseg_oracle.R <out.tsv> <bed dir>
# Rows: tag <TAB> kind <TAB> fields ...   kind: site (chr,start,end,score) of the input, seg (chr,start,end,ID,num.mark,seg.mean,startRow,endRow,seg.group)
.libPaths(c(Sys.getenv("MK_LIB", .libPaths()[1]), .libPaths())); suppressMessages({library(methylKit); library(GenomicRanges)})
args <- commandArgs(TRUE); out <- args[1]; beddir <- args[2]
con <- file(out, "w")
f <- function(x) formatC(x, digits = 17, format = "g")
set.seed(20260702)
mk <- function(chr, nsites, kind) {
  pos <- cumsum(sample(2:300, nsites, replace = TRUE)) + 1000
  lens <- c(); left <- nsites
  while (left > 0) { l <- min(left, sample(8:70, 1)); lens <- c(lens, l); left <- left - l }
  level <- rep(sample(c(0.08, 0.35, 0.55, 0.9, 0.95, 0.15), length(lens), replace = TRUE), lens)
  cov <- sample(15:60, nsites, replace = TRUE)
  if (kind == "raw") {
    numCs <- rbinom(nsites, cov, level)
    data.frame(chr = chr, start = pos, end = pos, strand = "+", coverage = cov, numCs = numCs, numTs = cov - numCs, stringsAsFactors = FALSE)
  } else {
    md <- round(rep(sample(c(-55, -30, 0, 5, 28, 60), length(lens), replace = TRUE), lens) + rnorm(nsites, 0, 6), 3)
    data.frame(chr = chr, start = pos, end = pos, strand = "+", pvalue = runif(nsites), qvalue = runif(nsites), meth.diff = md, stringsAsFactors = FALSE)
  }
}
raw <- do.call(rbind, list(mk("chr1", 700, "raw"), mk("chr2", 420, "raw"), mk("chr10", 300, "raw"), mk("chrX", 260, "raw")))
raw$numCs[c(5, 800)] <- 0; raw$numTs[c(5, 800)] <- 0; raw$coverage[c(5, 800)] <- 0   # coverage 0: NaN score
dif <- do.call(rbind, list(mk("chr1", 500, "diff"), mk("chr3", 350, "diff")))
mkraw <- function(d) new("methylRaw", d, sample.id = "S", assembly = "hg19", context = "CpG", resolution = "base")
mkdiff <- function(d) new("methylDiff", d, sample.ids = c("a", "b"), assembly = "hg19", context = "CpG", treatment = c(0, 1), destranded = TRUE, resolution = "base")
emit_sites <- function(tag, d, score) for (i in seq_len(nrow(d))) cat(tag, "\tsite\t", d$chr[i], "\t", d$start[i], "\t", d$end[i], "\t", ifelse(is.na(score[i]), "NaN", f(score[i])), "\n", sep = "", file = con)
emit_segs <- function(tag, s) {
  if (is.null(s)) return(invisible())
  for (i in seq_along(s)) cat(tag, "\tseg\t", as.character(seqnames(s))[i], "\t", start(s)[i], "\t", end(s)[i], "\t", s$ID[i], "\t", s$num.mark[i], "\t", f(s$seg.mean[i]), "\t",
                              s$startRow[i], "\t", s$endRow[i], "\t", if (is.null(s$seg.group)) "NA" else s$seg.group[i], "\n", sep = "", file = con)
}
run <- function(tag, obj, d, score, ...) {
  emit_sites(tag, d, score)
  r <- suppressWarnings(suppressMessages(tryCatch(methSeg(obj, diagnostic.plot = FALSE, ...), error = function(e) { cat(tag, "\terror\t", conditionMessage(e), "\n", sep = "", file = con); NULL })))
  emit_segs(tag, r); r
}
rawscore <- ifelse(raw$coverage == 0, NaN, 100 * raw$numCs / raw$coverage)
A <- run("A_raw_default", mkraw(raw), raw, rawscore)
run("B_raw_join", mkraw(raw), raw, rawscore, join.neighbours = TRUE)
run("C_diff_default", mkdiff(dif), dif, dif$meth.diff)
run("D_raw_type2", mkraw(raw), raw, rawscore, type = 2)
run("E_raw_alpha_minseg", mkraw(raw), raw, rawscore, alpha = 12, minSeg = 6, delta = 3, cyberWeight = 4)
run("F_raw_G13_E", mkraw(raw), raw, rawscore, G = 1:3, modelNames = "E")
run("G_raw_nomerge", mkraw(raw), raw, rawscore, segMedianT = c(0, 0), join.neighbours = TRUE)
run("H_raw_eps_segT", mkraw(raw), raw, rawscore, eps = 2.5, segMedianT = 40, maxInt = 25, G = 2:6)
if (!is.null(A)) {
  methSeg2bed(A, file.path(beddir, "A.bed"))
  methSeg2bed(A, file.path(beddir, "A_notrack.bed"), trackLine = NULL)
  methSeg2bed(A, file.path(beddir, "A_nocolor.bed"), colramp = NULL)
}
close(con)
