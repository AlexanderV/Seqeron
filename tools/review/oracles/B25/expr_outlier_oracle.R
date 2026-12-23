# ONCO-EXPR-001 oracle: runs the ORIGINAL Bioconductor code of GSVA (ssGSEA, combined z-score), singscore and copa on one matrix.
# No code of the packages is stored; give their paths. OS, ORT, MOST and CORG have no published program that could be found:
# they are written here from the equations of the papers with R's own median, mad, quantile (type 7) and t.test.
# usage: Rscript expr_outlier_oracle.R <GSVA R dir> <singscore R dir> <copa R dir> <matrix.tsv: gene, samples...> <number of normal samples>
#        (gene set = first quarter of the genes, down set = second quarter, stable genes = last quarter)
a <- commandArgs(TRUE); f <- function(...) file.path(...)
defs <- function(file, names) for (e in parse(file)) if (is.call(e) && identical(e[[1]], as.name("<-")) && deparse(e[[2]])[1] %in% names) eval(e, globalenv())
rowSds <- matrixStats::rowSds; colSums <- base::colSums
defs(f(a[1], "ssgsea.R"), c(".rndWalk", ".fastRndWalk")); defs(f(a[1], "zscore.R"), c(".scale_rows", ".compute_z_scores_block"))
setClass("GS", representation(g = "character")); geneIds <- function(x) x@g
`geneIds<-` <- function(x, value) { x@g <- value; x }                                     # stand-in for GSEABase::GeneSet
defs(f(a[2], "rankAndScoring.R"), c("rankExpr", "rankExprStable", "checkGenes", "calcBounds", "calcBoundsUnknownDir", "calcScores", "calcScoresUpDn", "singleSingscore"))
defs(f(a[3], "copa.R"), "do.copaFilter")
X <- as.matrix(read.table(a[4], sep = "\t", row.names = 1)); colnames(X) <- NULL; g <- rownames(X); n <- nrow(X); q <- n %/% 4; nn <- as.integer(a[5])
colnames(X) <- paste0("s", seq_len(ncol(X))); up <- 1:q; dn <- q + 1:q; st <- g[(n - q + 1):n]
out <- function(k, v) cat(k, sprintf("%.17g", as.numeric(v)), sep = "\t", fill = FALSE, "\n")
R <- matrixStats::colRanks(X, ties.method = "average", preserveShape = TRUE); storage.mode(R) <- "integer"
es <- sapply(seq_len(ncol(R)), function(j) { o <- order(R[, j], decreasing = TRUE); sapply(list(up, dn), function(s) {
  v <- .fastRndWalk(match(s, o), o, j, R^0.25); stopifnot(all.equal(v, .rndWalk(s, o, j, R, 0.25))); v }) })
out("ssgsea_up", es[1, ]); out("ssgsea_dn", es[2, ]); out("ssgsea_norm_up", es[1, ] / diff(range(es)))
Z <- .scale_rows(X, FALSE); out("zscore_up", .compute_z_scores_block(Z, list(up, dn), FALSE)[1, ])
gs <- function(i) new("GS", g = g[i]); r <- rankExpr(X); rs <- rankExprStable(X, stgenes = st)
for (w in 1:2) { m <- list(r, rs)[[w]]; p <- c("sing", "singstable")[w]
  s <- singleSingscore(m, gs(up)); out(paste0(p, "_up"), s$TotalScore); out(paste0(p, "_up_disp"), s$TotalDispersion)
  s <- singleSingscore(m, gs(up), gs(dn)); out(paste0(p, "_updn"), s$TotalScore); out(paste0(p, "_updn_disp"), s$TotalDispersion); out(paste0(p, "_dn"), s$DownScore) }
u <- r; s <- suppressWarnings(singleSingscore(u, gs(up), knownDirection = FALSE)); out("sing_undirected", s$TotalScore)
cl <- rep(1:2, c(nn, ncol(X) - nn)); st2 <- do.copaFilter(X, cl, -Inf, Inf, 0)                 # -Inf: no gene is filtered out
out("copa90", apply(st2[, cl == 2], 1, quantile, 0.9)); out("copa05", apply(st2[, cl == 2], 1, quantile, 0.05))
stat <- function(h) { x <- h[cl == 1]; y <- h[cl == 2]; s <- (h - median(h)) / mad(h); q <- quantile(s, c(.25, .75)); i <- q[2] - q[1]; sy <- s[cl == 2]
  qx <- quantile(x, c(.25, .75)); ix <- qx[2] - qx[1]; d <- median(c(abs(x - median(x)), abs(y - median(y))))
  c(sum(sy[sy > q[2] + i]), sum(sy[sy < q[1] - i]), sum(y[y > qx[2] + ix] - median(x)) / d, sum(y[y < qx[1] - ix] - median(x)) / d) }
S <- apply(X, 1, stat); for (k in 1:4) out(c("os_over", "os_under", "ort_over", "ort_under")[k], S[k, ])
tt <- function(v) unname(t.test(v[cl == 2], v[cl == 1], var.equal = TRUE)$statistic)
pw <- 1:(2 * q); t0 <- apply(Z[pw, ], 1, tt); sg <- if (mean(t0) < 0) -1 else 1; o <- pw[order(sg * t0, decreasing = TRUE)]; k <- 1
act <- function(k) colSums(Z[o[1:k], , drop = FALSE]) / sqrt(k); while (k < length(o) && sg * tt(act(k + 1)) > sg * tt(act(k))) k <- k + 1
out("corg_genes", o[1:k]); out("corg_score", tt(act(k)))
