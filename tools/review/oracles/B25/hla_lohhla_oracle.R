# ONCO-HLA-001 oracle: runs the ORIGINAL LOHHLA code (mskcc/lohhla, LOHHLAscript.R) on the unit-test inputs.
# LOHHLA has its own licence (non-commercial, no redistribution), so nothing of it is stored here: download
#   https://raw.githubusercontent.com/mskcc/lohhla/master/LOHHLAscript.R
# and pass its path. The script evaluates its function definitions and, unchanged, the block of the per-gene loop from
# "infer copy number using combined BAF and logR" to "propSupportiveSites"; only the pileup input is replaced.
# usage: Rscript hla_lohhla_oracle.R <LOHHLAscript.R> [example.10.DNA.IntegerCPN_CI.xls]      (reference run: R 4.3.3)
a <- commandArgs(TRUE); src <- readLines(a[1], warn = FALSE)
for (e in parse(text = src)) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
  identical(e[[3]][[1]], as.name("function"))) eval(e, globalenv())
block <- parse(text = src[grep("# infer copy number using combined BAF and logR", src, fixed = TRUE)[1]:grep("propSupportiveSites  *<- max", src)[1]])
# LOHHLA stops when a t interval is asked for constant values ("data are essentially constant"); report NA instead.
t.test.NA0 <- t.test.NA; t.test.NA <- function(x) tryCatch(t.test.NA0(x), error = function(e) list(stat = NA, conf.int = c(NA, NA)))
p <- function(n, ...) cat(sprintf("%-22s", n), sprintf("%.17g", c(...)), "\n")

run <- function(name, d1, d2, s1, s2, u1, u2, rho, psi, M, minCov = 30, binSize = 150, normal = TRUE) {
  e <- new.env(parent = globalenv())
  with(e, { gamma <- 1; HLA_A_type1 <- "1"; HLA_A_type2 <- "2" })
  e$tumorPurity <- rho; e$tumorPloidy <- psi; e$MultFactor <- if (normal) M else 1; e$binSize <- binSize
  e$missMatchPositions <- list(diffSeq1 = s1, diffSeq2 = s2)
  for (k in 1:2) {
    d <- list(d1, d2)[[k]]; u <- list(u1, u2)[[k]]; s <- list(s1, s2)[[k]]
    if (!normal) d$n <- minCov + 1
    d <- d[d$n > minCov, ]
    e[[paste0("HLA_A_type", k, "tumorCov")]] <- setNames(d$t, d$pos); e[[paste0("HLA_A_type", k, "normalCov")]] <- setNames(d$n, d$pos)
    m <- d$pos[d$pos %in% s]; i <- match(m, u$pos); z <- function(v) ifelse(is.na(v), 0, v)
    e[[paste0("HLA_A_type", k, "tumorCov_mismatch_unique")]] <- setNames(z(u$t[i]) + 1, m)
    e[[paste0("HLA_A_type", k, "normalCov_mismatch_unique")]] <- setNames(if (normal) z(u$n[i]) + 1 else rep(minCov + 1, length(m)), m)
  }
  for (x in block) suppressWarnings(eval(x, e))
  cat("==", name, "\n")
  with(e, {
    p("logR at sites", HLAtype1Log2MedianCoverageAtSites, HLAtype2Log2MedianCoverageAtSites)
    p("sites, support", numMisMatchSitesCov, propSupportiveSites)
    for (x in c("withBAF_bin", "withoutBAFBin", "withBAF", "withoutBAF")) for (al in c("nA", "nB")) {
      v <- paste0(al, "_rawVal_", x); p(paste(al, x), get(v), get(paste0(v, "_lower")), get(paste0(v, "_upper"))) }
    p("paired, unpaired uniq", PVal_unique, UnPairedPval_unique); p("paired, unpaired all", PVal, UnPairedPval)
    # paper wording: median per bin, then median over bins
    p("SiteMedian nA nB", sapply(c("nAcombinedBin", "nBcombinedBin"), function(col) median(tapply(combinedTable[[col]], combinedTable$binNum, median, na.rm = TRUE), na.rm = TRUE)))
  })
  invisible(e)
}

# Synthetic locus: Park-Miller generator x <- 16807 x mod (2^31 - 1), so that the C# test builds the same depths.
locus <- function(seed, from, to, percent) {
  x <- seed; nx <- function() { x <<- (16807 * x) %% 2147483647; x }
  pos <- from:to; t <- n <- numeric(length(pos))
  for (i in seq_along(pos)) { r <- nx(); n[i] <- if (r %% 17 == 0) 20 else 50 + r %% 41; q <- nx(); t[i] <- (n[i] * percent * (80 + q %% 41)) %/% 10000 }
  data.frame(pos = pos, t = t, n = n)
}
uniq <- function(d, s) { d <- d[d$pos %in% s, ]; data.frame(pos = d$pos, t = d$t %/% 8, n = d$n %/% 8) }
p1 <- c(seq(60, 497, 23), 500, 501, 502, seq(520, 690, 17), 700, 700, seq(720, 960, 29))
p2 <- c(seq(60, 497, 23), 500, 500, 500, seq(520, 690, 17) - 3, 697, 698, seq(720, 960, 29) - 1)
go <- function(name, pc1, pc2, ...) { d1 <- locus(12345, 41, 1000, pc1); d2 <- locus(67890, 38, 990, pc2)
  run(name, d1, d2, p1, p2, uniq(d1, p1), uniq(d2, p2), ...) }
go("LOH of allele 2", 130, 25, .6, 2.3, 1.15)
go("balanced", 100, 98, .7, 2, .97)
go("allele 2 nearly absent", 115, 2, .8, 3.1, 1.3)
go("nearly no tumour reads", 1, 2, .8, 3.1, 1.3)
go("no matched normal", 130, 25, .6, 2.3, 1.15, normal = FALSE)
go("bin 400, depth > 60", 60, 140, .45, 3.4, .8, minCov = 60, binSize = 400)
p("funCalcN", funCalcN_withBAF(log2(1.1), .9, 2.5, .65, 1), funCalcN_withoutBAF(log2(.4), 2.5, .65, 1))
p("qt", qt(.975, c(1, 2, 9, 91, 3.7, 1e5)), qt(c(.1, .6, 1e-12), 5))

# LOHHLA's published example (HLA-A*01:01:01:01 / A*24:02:01:01): site table in, summary of the unbinned columns out.
if (length(a) > 1) {
  x <- read.delim(a[2]); d <- function(k) data.frame(pos = x[[paste0("missMatchseq", k)]], t = x[[paste0("TumorCov_type", k)]], n = x[[paste0("NormalCov_type", k)]])
  p("example nBin first/median", with(x, c(sapply(list(nAcombinedBin, nBcombinedBin), function(v) c(median(v[!duplicated(binNum)]), median(tapply(v, binNum, median))))))) }
