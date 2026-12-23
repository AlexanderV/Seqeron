# ONCO-SV-001 oracle: runs the ORIGINAL ShatterSeek functions (parklab/ShatterSeek, commit 3b3f4cd) on given SV / CN calls.
# ShatterSeek is GPL-3 / "free for academic use only", so nothing of it is stored: clone it and pass its path.
# Two defects of that code are patched in memory (both contradict its own tutorial and Supplementary Note 1):
#   P1 the selection of translocations tests pos1 instead of pos2 for the second breakend;
#   P2 class SVs swaps the two breakends when pos1 > pos2 without swapping the strands (also for translocations).
# The enrichment and exponential p-values are recomputed from all SVs with binom.test / ks.test as the Note describes: the
# original computes them on a table that its own loop has already filtered, and tests positions instead of distances.
# usage: Rscript sv_shatterseek_oracle.R <ShatterSeek dir> <sv.tsv: chrom1 pos1 strand1 chrom2 pos2 strand2, translocations in
#        genome order> <cn.tsv: chrom start end total_cn>                 needs Bioconductor GenomicRanges, graph; R 4.3.3
suppressMessages({library(GenomicRanges); library(MASS); library(graph); library(foreach)})
a <- commandArgs(TRUE); load(file.path(a[1], "R/sysdata.rda"))
rd <- function(f) paste(readLines(file.path(a[1], "R", f), warn = FALSE), collapse = "\n")
crit <- rd("function_criteria.R"); main <- rd("shatterseek.R")
p1 <- "inter$chrom2 == cand & inter$pos1 >="; p2 <- ".Object@pos1>.Object@pos2)"
stopifnot(grepl(p1, crit, fixed = TRUE), grepl(p2, main, fixed = TRUE))
crit <- sub(p1, "inter$chrom2 == cand & inter$pos2 >=", crit, fixed = TRUE)
main <- sub(p2, ".Object@pos1>.Object@pos2 & .Object@chrom1==.Object@chrom2)", main, fixed = TRUE)
for (src in c(rd("ancillary_functions.R"), crit, main)) eval(parse(text = src), globalenv())
ch <- c("character", "numeric", "character"); sv <- read.table(a[2], header = TRUE, sep = "\t", colClasses = c(ch, ch)); names(sv) <- c("c1", "p1", "s1", "c2", "p2", "s2")
cn <- read.table(a[3], header = TRUE, sep = "\t", colClasses = c("character", rep("numeric", 3))); names(cn) <- c("c", "s", "e", "n")
type <- ifelse(sv$c1 != sv$c2, "TRA", c("+-" = "DEL", "-+" = "DUP", "++" = "h2hINV", "--" = "t2tINV")[paste0(sv$s1, sv$s2)])
invisible(capture.output(r <- suppressWarnings(shatterseek(
  SVs(chrom1 = sv$c1, pos1 = sv$p1, chrom2 = sv$c2, pos2 = sv$p2, SVtype = unname(type), strand1 = sv$s1, strand2 = sv$s2),
  CNVsegs(chrom = cn$c, start = cn$s, end = cn$e, total_cn = cn$n)))))
ks <- function(b) { b <- sort(b); d <- diff(b); if (length(b) < 6 || mean(d) == 0) NaN else suppressWarnings(ks.test(d, "pexp", 1 / mean(d))$p.value) }
z <- function(x) ifelse(is.na(x), 0, x)
size <- r@detail$maxClusterSize[, 2]
for (i in which(size > 0)) {
  q <- r@chromSummary[i, ]; k <- as.character(q$chrom); b <- c(sv$p1[sv$c1 == k], sv$p2[sv$c2 == k])
  cl <- as.numeric(unlist(r@detail$connComp[sapply(r@detail$connComp, length) == size[i]])); v <- r@detail$SV[cl, ]; v <- v[v$chrom1 == k, ]
  t <- c(sv$p1[sv$c1 == k & sv$c2 != k], sv$p2[sv$c2 == k & sv$c1 != k]); t <- t[t >= q$start & t <= q$end]
  n <- sum(sv$c1 == k | sv$c2 == k)
  cat(sprintf("%s\t%.0f\t%.0f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.15g\t%.15g\t%.15g\t%.15g\n", k, q$start, q$end, nrow(v), z(q$number_TRA),
    q$number_DEL, q$number_DUP, q$number_h2hINV, q$number_t2tINV, z(q$number_CNV_segments), z(q$max_number_oscillating_CN_segments_2_states),
    q$pval_fragment_joins, binom.test(n, nrow(sv), info_mappa$tot[info_mappa$V1 == k] / sum(as.numeric(info_mappa$tot)))$p.value,
    ks(c(v$pos1, v$pos2, t)), ks(b)))
}
