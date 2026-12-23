# ONCO-SV-001 oracle: runs the ORIGINAL gGnome simple(), del(), dup() and qrp() (mskilab-org/gGnome 0.1.1) on tables of segments and
# junctions. Needs the gGnome, gUtils and (for del / dup) fishHook packages (GitHub mskilab-org); no code or data of them is stored here.
# usage: Rscript sv_gGnome_simple_oracle.R <simple|tra|del|dup|delw|dupw|qrp> <case dir>       every <n>.seg / <n>.jun -> <n>.<mode>.exp (existing files are kept)
#        Rscript sv_gGnome_simple_oracle.R random <case dir> <cases> <seed>          random genomes with planted events
#        Rscript sv_gGnome_simple_oracle.R export <case dir> <*.jabba.simple.rds ..> JaBbA graphs, chromosomes 1-22, X, Y
# <n>.seg: chrom start end cn (NA = unknown)   <n>.jun: c1 p1 s1 c2 p2 s2 cn (strands PCAWG)   junction ids are 0-based rows
# mode "tra" is simple() with the reciprocal rule of the paper: the program counts coverage steps instead of loci and pairs a junction
# with itself, so it never reports a reciprocal pair as one event. Only the translocation block is replaced, by a restatement of the text.
suppressMessages(suppressWarnings({library(gGnome); library(gUtils); library(data.table)})); setDTthreads(1)
a <- commandArgs(TRUE); mode <- a[1]; dir <- a[2]; CHR <- c(1:22, "X", "Y")
path <- function(k, e) file.path(dir, paste0(k, ".", e))
save <- function(k, seg, jun) { fwrite(seg, path(k, "seg"), sep = "\t", col.names = FALSE, scipen = 50, quote = FALSE, na = "NA"); fwrite(jun, path(k, "jun"), sep = "\t", col.names = FALSE, scipen = 50, quote = FALSE) }
side <- function(s) ifelse(s == "+", "right", "left")
build <- function(k) {
  g <- fread(path(k, "seg"), header = FALSE, col.names = c("c", "s", "e", "cn"), colClasses = list(character = 1), na.strings = "NA")
  j <- fread(path(k, "jun"), header = FALSE, col.names = c("c1", "p1", "s1", "c2", "p2", "s2", "cn"), colClasses = list(character = c(1, 3, 4, 6)))
  id <- function(ch, p, st) mapply(function(x, b, d) which(g$c == x & (if (d == "+") g$e else g$s) == b), ch, p, st)
  ab <- which(head(g$c, -1) == tail(g$c, -1)); sl <- g[, .(m = max(e)), by = c]
  E <- rbind(data.table(n1 = ab, n1.side = "right", n2 = ab + 1L, n2.side = "left", type = "REF", cn = 1),
             j[, .(n1 = id(c1, p1, s1), n1.side = side(s1), n2 = id(c2, p2, s2), n2.side = side(s2), type = "ALT", cn = cn)])
  gG(nodes = GRanges(g$c, IRanges(g$s, g$e), cn = as.numeric(g$cn), seqlengths = setNames(sl$m, sl$c)), edges = E)
}
alt <- function(r, k) {  # ALT edges with the 0-based row of the junction table, found by the breakends
  j <- fread(path(k, "jun"), header = FALSE, colClasses = list(character = c(1, 3, 4, 6))); n <- r$nodes$dt; e <- r$edges$dt[type == "ALT"]
  b <- function(c, p, s) paste(c, format(p, scientific = FALSE, trim = TRUE), s); w <- function(x, y) ifelse(x < y, paste(x, y), paste(y, x))
  q <- function(i, s) b(as.character(n$seqnames[i]), ifelse(s == "right", n$end[i], n$start[i]), ifelse(s == "right", "+", "-"))
  e[, jid := match(w(q(n1, n1.side), q(n2, n2.side)), w(b(j$V1, j$V2, j$V3), b(j$V4, j$V5, j$V6))) - 1L]; stopifnot(!anyNA(e$jid), !anyDuplicated(e$jid)); e }
if (mode == "export") { k <- 0
  for (f in a[-(1:2)]) { gg <- suppressWarnings(gG(jabba = f)); n <- gg$nodes$dt; e <- gg$edges$dt[type == "ALT"]
    p <- function(i, s) ifelse(s == "right", n$end[i], n$start[i]); st <- function(s) ifelse(s == "right", "+", "-")
    j <- e[, .(c1 = as.character(n$seqnames[n1]), p1 = p(n1, n1.side), s1 = st(n1.side), c2 = as.character(n$seqnames[n2]), p2 = p(n2, n2.side), s2 = st(n2.side), cn)]
    s <- n[as.character(seqnames) %in% CHR, .(c = as.character(seqnames), start, end, cn)][order(match(c, CHR), start)]
    save(paste0("c", k), s, j[c1 %in% CHR & c2 %in% CHR]); k <- k + 1 }
} else if (mode == "random") { set.seed(as.integer(a[4]))
  for (k in seq_len(as.integer(a[3])) - 1) {
    nc <- sample(3:8, 1); len <- sample(2e7:9e7, nc); J <- list(); add <- function(...) J[[length(J) + 1]] <<- list(...)
    pos <- function(c) sample(1e5:(len[c] - 1e5), 1); jit <- function() sample(c(0, 1, 2, 500, 9999, 10000, 20000, 20001, 20002, 3e4, 2e5, 9.99e5, 1e6, 1.1e6), 1)
    cl <- function(x, c) max(2, min(len[c] - 1, x))
    for (r in seq_len(sample(0:4, 1))) { c <- sample(nc, 1); p <- pos(c); q <- cl(p + sample(c(200, 5e4, 1e6), 1), c); n <- sample(1:2, 1)
      m <- if (runif(1) < .8) n else n + 1; d1 <- sample(c(-1, 1), 1) * jit(); d2 <- sample(c(-1, 1), 1) * jit(); s <- sample(c("+", "-"), 1); t <- if (runif(1) < .9) setdiff(c("+", "-"), s) else s
      add(c, p, s, c, q, s, n); add(c, cl(p + d1, c), t, c, cl(q + d2, c), t, m) }
    for (r in seq_len(sample(0:3, 1))) { cc <- sample(nc, 2); p <- pos(cc[1]); q <- pos(cc[2]); s <- sample(c("+", "-"), 2, TRUE); o <- c("+" = "-", "-" = "+")
      add(cc[1], p, s[1], cc[2], q, s[2], 1); if (runif(1) < .6) add(cc[1], cl(p + jit(), cc[1]), if (runif(1) < .9) o[[s[1]]] else s[1], cc[2], cl(q - jit(), cc[2]), o[[s[2]]], sample(1:2, 1)) }
    for (ty in c("del", "dup")) { s <- if (ty == "del") c("+", "-") else c("-", "+")
      for (r in seq_len(sample(0:5, 1))) { c <- sample(nc, 1); p <- pos(c); add(c, p, s[1], c, cl(p + round(10^runif(1, 2.5, 7.2)), c), s[2], sample(1:4, 1)) }
      for (r in seq_len(sample(0:3, 1))) { c <- sample(nc, 1); p <- pos(c); for (i in seq_len(sample(2:7, 1))) { b <- cl(p + sample(0:8e5, 1), c); add(c, b, s[1], c, cl(b + sample(9990:1e6, 1), c), s[2], sample(1:2, 1)) } } }
    if (!length(J)) next
    j <- rbindlist(J); setnames(j, c("c1", "p1", "s1", "c2", "p2", "s2", "cn")); j <- unique(j[p1 != p2 | c1 != c2], by = 1:6)
    cut <- unique(rbind(j[, .(c = c1, e = ifelse(s1 == "+", p1, p1 - 1))], j[, .(c = c2, e = ifelse(s2 == "+", p2, p2 - 1))], data.table(c = seq_len(nc), e = len)))[order(c, e)]
    base <- sample(1:4, 1); seg <- cut[, .(s = c(1, head(e, -1) + 1), e = e, cn = pmax(0, base + sample(c(0, 0, 0, 0, 0, 0, 1, -1, 5), .N, TRUE))), by = c]
    if (runif(1) < .7) seg[, cn := cn[1], by = c]
    save(paste0("r", k), seg, j) }
} else for (f in list.files(dir, "\\.seg$")) if (!file.exists(sub("seg$", paste0(mode, ".exp"), file.path(dir, f)))) { k <- sub("\\.seg$", "", f); gg <- build(k); out <- character()
  if (mode %in% c("simple", "tra")) {
    r <- suppressMessages(suppressWarnings(simple(gg))); e <- alt(r, k); m <- r$meta$simple
    # the marks of the program are rows of the event table; ids by the breakends in the footprint
    if (NROW(m)) for (i in seq_len(nrow(m))) { x <- e[, sort(jid[which(simple == m$simple[i])])]
      if (m$type[i] == "tra" && mode == "tra") next
      out <- c(out, paste(m$type[i], paste(x, collapse = " "), if (m$type[i] == "tra") "NA\tNA" else paste(m$jcn[i], m$ncn.left[i], sep = "\t"), sep = "\t")) }
    if (mode == "tra") { j <- fread(path(k, "jun"), header = FALSE, col.names = c("c1", "p1", "s1", "c2", "p2", "s2", "cn"), colClasses = list(character = c(1, 3, 4, 6)))[, id := .I - 1L]
      t <- j[c1 != c2]; b <- rbind(t[, .(c = c1, p = p1, s = s1, id)], t[, .(c = c2, p = p2, s = s2, id)]); w <- GRanges(b$c, IRanges(b$p, width = 1), side = b$s, id = b$id)
      sh <- gg$edges[type == "ALT"]$shadow; sh$class <- gg$edges[type == "ALT"]$class[sh$id]; loci <- GenomicRanges::reduce(w + 1e4)
      l <- gr2dt(w %*% (loci %Q% (seqnames %in% names(which(table(as.character(seqnames(loci))) == 1)))))      # one locus per chromosome
      if (!NROW(l)) l <- data.table(id = integer(), subject.id = integer(), side = character()); l[, n := .N, by = subject.id]; l[, st := uniqueN(side), by = subject.id]; l <- l[n == 1 | (n == 2 & st == 2)]
      key <- l[, .(k = paste(sort(subject.id), collapse = " "), N = .N, n = max(n), nn = min(n)), by = id][N == 2 & n == nn]
      dirty <- unique((w %&% ((sh %Q% (class != "TRA-like")) + 1e6))$id); ev <- key[, .(ids = list(sort(id)), n = n[1]), by = k]
      for (i in seq_len(nrow(ev))) { x <- ev$ids[[i]]; if (length(x) == ev$n[i] && !any(x %in% dirty)) out <- c(out, paste("tra", paste(x, collapse = " "), max(j$cn[x + 1]), NA, sep = "\t")) } }
  } else if (mode %in% c("del", "dup")) { cl <- c(del = "rigma", dup = "pyrgo")[[mode]]
    r <- tryCatch(suppressMessages(suppressWarnings(get(mode, asNamespace("gGnome"))(gg))), error = function(e) conditionMessage(e))
    if (is.character(r)) out <- paste("ERROR", r) else { e <- alt(r, k)
      if (NROW(r$meta[[mode]])) out <- paste(mode, sort(e$jid[!is.na(e[[mode]])]), sep = "\t")
      m <- r$meta[[cl]]; if (NROW(m)) out <- c(out, sprintf("%s\t%s\t%d\t%g\t%g\t%s", cl, sapply(m[[cl]], function(i) paste(sort(e$jid[which(e[[cl]] == i)]), collapse = " ")), as.integer(m$depth), m$min.cn, m$max.cn, m$footprint)) }
  } else if (mode %in% c("delw", "dupw")) {  # the windows of the fishHook model below the false discovery rate
    r <- tryCatch(suppressMessages(suppressWarnings(get(substr(mode, 1, 3), asNamespace("gGnome"))(gg, return.fish = TRUE))), error = function(e) conditionMessage(e))
    if (is.character(r)) out <- paste("ERROR", r) else if (inherits(r, "FishHook")) { w <- as.data.table(r$res)[fdr < 0.5]
      if (nrow(w)) out <- w[, sprintf("%s:%.0f-%.0f\t%d\t%.3E\t%s\t%s", seqnames, start, end, as.integer(count), as.numeric(count.pred), format(p, scientific = TRUE, trim = TRUE), fdr), by = seq_len(nrow(w))]$V1 }
  } else if (mode == "qrp") {
    for (p in c("strict", "one_to_one", "loose")) { r <- tryCatch(suppressMessages(suppressWarnings(qrp(gg$copy, breakend_pairing = p, mark = FALSE))), error = function(e) conditionMessage(e))
      if (is.character(r)) { out <- c(out, paste(p, "ERROR", r)); next }
      e <- alt(r, k); for (q in c("qrppos", "qrpmin", "qrpmix")) if (NROW(r$meta[[q]])) out <- c(out, sprintf("%s\t%s\t%s", p, q, sapply(r$meta[[q]]$ecluster, function(i) paste(sort(e$jid[which(e$ecluster == i)]), collapse = " ")))) }
  }
  writeLines(sort(out, method = "radix"), path(k, paste0(mode, ".exp"))) }
