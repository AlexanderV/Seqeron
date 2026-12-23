# ONCO-SV-001 oracle: runs the ORIGINAL gGnome tic() (mskilab-org/gGnome 0.1.1) on junction tables.
# Needs the gGnome and gUtils packages (GitHub mskilab-org); no code of them is stored here.
# usage: Rscript sv_gGnome_tic_oracle.R <cases.tsv: case id c1 p1 s1 c2 p2 s2> [min.length]   strands: PCAWG convention (+/- = deletion)
# prints per case: sorted junction ids, P(ath) or C(ycle), number of chromosomes of the inserted nodes, footprint of the inserted segments
suppressMessages(suppressWarnings({library(gGnome); library(gUtils); library(GenomicRanges); library(data.table)}))
sl <- setNames(rep(300000000, 24), c(1:22, "X", "Y")); flip <- c("+" = "-", "-" = "+")   # gUtils: '-' = sequence to the left is joined
a <- commandArgs(TRUE); ml <- if (length(a) > 1) as.integer(a[2]) else 2
d <- fread(a[1], colClasses = list(character = c("c1", "c2")))
for (k in unique(d$case)) {
  x <- d[case == k]; g <- function(c, p, s) GRanges(c, IRanges(p, width = 1), strand = flip[s], seqlengths = sl)
  grl <- grl.pivot(GRangesList(g(x$c1, x$p1, x$s1), g(x$c2, x$p2, x$s2))); values(grl)$id <- x$id
  r <- tryCatch(suppressWarnings({
    gg <- gG(breaks = GRanges(names(sl), IRanges(1, sl), seqlengths = sl), junctions = jJ(grl))
    out <- tic(gg, min.length = ml); m <- out$meta$tic
    if (is.null(m) || nrow(m) == 0) "none" else {
      e <- out$edges$dt[!is.na(tic), .(ids = paste(sort(as.integer(id)), collapse = " ")), by = tic]
      n <- as.data.table(out$nodes$gr)[!is.na(tic)]
      f <- n[, .(fp = gr.string(reduce(GRanges(seqnames, IRanges(start, end)))) |> sort() |> paste(collapse = " ")), by = tic]
      paste(sort(m[, sprintf("%s:%s:%d:%s", e$ids[match(tic, e$tic)], ifelse(circular, "C", "P"), num.chrom, f$fp[match(tic, f$tic)])], method = "radix"), collapse = ";") }
  }), error = function(e) paste("ERROR", conditionMessage(e)))
  cat(k, "\t", r, "\n", sep = "")
}
