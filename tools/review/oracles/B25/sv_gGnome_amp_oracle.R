# ONCO-SV-001 oracle: runs the ORIGINAL gGnome amp() (mskilab-org/gGnome 0.1.1) on JaBbA graphs, unchanged and with random changes of
# the copy numbers, and writes the graphs as plain tables. Needs the gGnome package; no code or data of it is stored here.
# usage: Rscript sv_gGnome_amp_oracle.R <out dir> <changed copies per graph> <seed> <*.jabba.simple.rds ...>   (the package ships 15)
# out: <n>.seg (chrom start end cn), <n>.jun (c1 p1 s1 c2 p2 s2 cn; strands PCAWG), <n>.exp (nos flag, type, fbi.cn, n.jun, n.jun.high, max.jcn, max.cn, segments, junctions)
suppressMessages(suppressWarnings({library(gGnome); library(data.table)}))
a <- commandArgs(TRUE); dir <- a[1]; copies <- as.integer(a[2]); set.seed(as.integer(a[3])); k <- 0
for (f in a[-(1:3)]) for (rep in 0:copies) {
  gg <- suppressWarnings(gG(jabba = f)); n <- length(gg$nodes); e <- gg$edges$dt
  if (rep > 0) {  # amplify random runs of nodes, their junctions, and change some junctions
    cn <- gg$nodes$dt$cn
    for (r in seq_len(sample(1:6, 1))) { i <- sample(n, 1); w <- i:min(n, i + sample(1:60, 1)); cn[w] <- round(cn[w] * runif(1, 1, 12)) }
    gg$nodes$mark(cn = cn); alt <- which(e$type == "ALT"); j <- e$cn
    j[alt] <- pmax(1, round(pmin(cn[e$n1[alt]], cn[e$n2[alt]], na.rm = TRUE) * runif(length(alt), 0, sample(c(.1, .4, 1), 1))))
    j[is.na(j) | !is.finite(j)] <- 1; gg$edges$mark(cn = j)
  }
  x <- gg$nodes$dt; e <- gg$edges$dt[type == "ALT"]; b <- file.path(dir, k)
  p <- function(i, s) ifelse(s == "right", x$end[i], x$start[i]); s <- function(s) ifelse(s == "right", "+", "-")
  fwrite(x[!is.na(cn), .(seqnames, start, end, cn)], paste0(b, ".seg"), sep = "\t", col.names = FALSE, scipen = 50)
  fwrite(e[, .(x$seqnames[n1], p(n1, n1.side), s(n1.side), x$seqnames[n2], p(n2, n2.side), s(n2.side), cn)], paste0(b, ".jun"), sep = "\t", col.names = FALSE, scipen = 50)
  out <- NULL
  for (nos in c(FALSE, TRUE)) {
    r <- suppressWarnings(amp(gG(nodes = gg$nodes$gr, edges = gg$edges$dt), mark = FALSE, mark.nos = nos))$meta$amp
    if (length(r) && nrow(r)) out <- rbind(out, r[, .(nos = as.integer(nos), type, fbi.cn, n.jun, n.jun.high, max.jcn, max.cn,
      seg = sapply(strsplit(nodes, ","), function(q) { q <- x[as.integer(q)]; paste(sort(paste0(q$seqnames, ":", q$start), method = "radix"), collapse = " ") }),
      jun = sapply(strsplit(edges, ","), function(q) paste(sort(match(as.integer(q), e$edge.id) - 1), collapse = " ")))])
  }
  if (is.null(out)) file.create(paste0(b, ".exp")) else fwrite(out, paste0(b, ".exp"), sep = "\t", col.names = FALSE, scipen = 50)
  k <- k + 1
}
cat(k, "graphs\n")
