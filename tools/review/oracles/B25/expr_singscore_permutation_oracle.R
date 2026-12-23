# ONCO-EXPR-001 oracle: runs the ORIGINAL Bioconductor singscore generateNull() and getPvals(). Needs the singscore package; nothing of it is stored here.
# usage: Rscript expr_singscore_permutation_oracle.R <out dir> <genes> <samples> <repetitions> <seed>
# writes expr.tsv (gene, samples...), sets.tsv (mode, repetition, up genes, down genes) and expected.tsv
#   score/p: mode, "score"|"p", samples...     null: mode, repetition, samples...
# modes: up, updn, stable (updn against stable genes), undirected (generateNull ignores knownDirection, so its null is replaced here by
# simpleScore(knownDirection = FALSE) on the same sets; "undirected_program" holds what the program itself returns)
suppressMessages(suppressWarnings({library(singscore); library(GSEABase); library(BiocParallel)}))
a <- commandArgs(TRUE); d <- a[1]; dir.create(d, showWarnings = FALSE); n <- as.integer(a[2]); m <- as.integer(a[3]); B <- as.integer(a[4]); seed <- as.integer(a[5])
set.seed(seed); X <- matrix(round(rexp(n * m), 2), n, m, dimnames = list(paste0("g", seq_len(n)), paste0("s", seq_len(m))))  # ties on purpose
k <- max(3, n %/% 20); up <- rownames(X)[1:k]; dn <- rownames(X)[k + seq_len(k + 2)]; st <- tail(rownames(X), 9); X[up, 1] <- X[up, 1] + 1; X[dn, 1] <- X[dn, 1] / 3; X <- round(X, 2)
par <- function() SerialParam(); W <- function(x, f) write.table(x, file.path(d, f), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
num <- function(v) sprintf("%.17g", as.numeric(v)); E <- S <- list(); GS <- function(g) GeneSet(g)
for (mode in c("up", "updn", "stable", "undirected")) {
  r <- if (mode == "stable") rankGenes(X, stableGenes = st) else rankGenes(X); two <- mode %in% c("updn", "stable"); kd <- mode != "undirected"
  A <- list(upSet = GS(up), knownDirection = kd); if (two) A$downSet <- GS(dn)
  sc <- do.call(simpleScore, c(list(r), A)); N <- do.call(generateNull, c(A, list(rankData = r, B = B, ncores = 1, seed = seed, useBPPARAM = par())))
  p <- par(); p$RNGseed <- seed; p$workers <- 1; tot <- k + if (two) length(dn) else 0                      # the sets that generateNull has drawn
  D <- bplapply(1:B, function(i) sample(rownames(r), size = tot, replace = FALSE), BPPARAM = p)
  again <- t(sapply(D, function(g) { g <- as.character(g); q <- list(r, upSet = GS(g[1:k]), knownDirection = kd); if (two) q$downSet <- GS(g[-(1:k)]); do.call(simpleScore, q)[, 1] }))
  if (kd) stopifnot(identical(unname(as.matrix(N)), unname(again))) else { E <- c(E, list(c("undirected_program", "p", num(getPvals(N, sc))))); N <- again; colnames(N) <- colnames(X) }
  S <- c(S, lapply(seq_len(B), function(i) c(mode, i, paste(D[[i]][1:k], collapse = " "), if (two) paste(D[[i]][-(1:k)], collapse = " ") else "-")))
  E <- c(E, list(c(mode, "score", num(sc[, 1]))), list(c(mode, "p", num(getPvals(N, sc)))), lapply(seq_len(B), function(i) c(mode, i, num(unlist(N[i, ])))))
}
W(cbind(rownames(X), X), "expr.tsv"); W(do.call(rbind, S), "sets.tsv"); W(do.call(rbind, E), "expected.tsv"); W(rbind(up = paste(up, collapse = " "), dn = paste(dn, collapse = " "), st = paste(st, collapse = " ")), "signature.tsv")
