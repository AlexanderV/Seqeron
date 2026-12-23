# ONCO-SV-001 oracle: runs the ORIGINAL gGnome chromoplexy() (mskilab-org/gGnome 0.1.1) on junction tables.
# Needs the gGnome and gUtils packages (GitHub mskilab-org); no code of them is stored here.
# usage: Rscript sv_gGnome_chromoplexy_oracle.R <cases.tsv: case id c1 p1 s1 c2 p2 s2 cn>   strands: PCAWG convention (+/- = deletion)
suppressMessages(suppressWarnings({library(gGnome); library(gUtils); library(GenomicRanges); library(data.table)}))
sl <- setNames(rep(300000000, 24), c(1:22, "X", "Y")); flip <- c("+" = "-", "-" = "+")   # gUtils: '-' = sequence to the left is joined
d <- fread(commandArgs(TRUE)[1], colClasses = list(character = c("c1", "c2")))
for (k in unique(d$case)) {
  x <- d[case == k]; g <- function(c, p, s) GRanges(c, IRanges(p, width = 1), strand = flip[s], seqlengths = sl)
  grl <- grl.pivot(GRangesList(g(x$c1, x$p1, x$s1), g(x$c2, x$p2, x$s2))); values(grl)$cn <- x$cn; values(grl)$id <- x$id
  r <- tryCatch(suppressWarnings({
    gg <- gG(breaks = GRanges(names(sl), IRanges(1, sl), seqlengths = sl), junctions = jJ(grl)); gg$nodes$mark(cn = 2)
    out <- chromoplexy(gg); m <- out$meta$chromoplexy
    if (is.null(m) || nrow(m) == 0) "none" else {
      e <- out$edges$dt[!is.na(chromoplexy), .(ids = paste(sort(as.integer(id)), collapse = " ")), by = chromoplexy]
      paste(sort(m[, sprintf("%d,%d,%d,%d:%s", njun, nfp.major, nfp.minor, num.other, e$ids[match(chromoplexy, e$chromoplexy)])], method = "radix"), collapse = ";") }
  }), error = function(e) paste("ERROR", conditionMessage(e)))
  cat(k, "\t", r, "\n", sep = "")
}
