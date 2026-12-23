# ONCO-EXPR-001 oracle: runs the ORIGINAL Bioconductor package OUTRIDER (CC BY-NC 4.0; not part of this repository) on a count table.
# usage: Rscript outrider_oracle.R <counts.tsv: gene, samples...> <none|pca|autoencoder> <q> <default|tight> <excluded samples, e.g. 0 or 3,7> <out prefix>
# "tight" gives the package's own objective functions stricter optimiser settings, so that every step reaches its minimum.
# In mode none the package cannot compute z-scores (it asks for a fitted autoencoder); the fitted means are handed to it as normalisation factors.
suppressPackageStartupMessages(library(OUTRIDER)); register(SerialParam())
a <- commandArgs(TRUE); k <- as.matrix(read.table(a[1], sep = "\t", row.names = 1)); mode(k) <- "integer"; colnames(k) <- paste0("s", seq_len(ncol(k)))
tight <- a[4] == "tight"; ods <- estimateSizeFactors(OutriderDataSet(countData = k)); ex <- as.integer(strsplit(a[5], ",")[[1]])
if (any(ex > 0)) OUTRIDER:::`sampleExclusionMask<-`(ods, seq_len(ncol(k)) %in% ex) -> ods
ctl <- if (tight) list(factr = 1, pgtol = 0, maxit = 20000, lmm = 20) else list()
if (tight) { # fit(): same likelihood and start, stricter optimum, theta limited to the interval of the paper
  f <- function(index, ctsData, normF, excludeMask) { d <- ctsData[index, ]; if (is.matrix(normF)) normF <- normF[index, ]
    m <- excludeMask[index, ] == 1; d <- d[m]; normF <- normF[m]; best <- NULL
    for (s in c(NA, 0.05, 0.5, 5, 50, 500)) { p <- OUTRIDER:::initialSizeMu(d, normF); p["size"] <- min(max(if (is.na(s)) p["size"] else s, 0.011), 999)
      for (r in 1:3) { e <- optim(p, OUTRIDER:::loglikelihood, OUTRIDER:::gradloglikelihood, x = d, SizeF = normF, method = "L-BFGS-B", lower = c(.01, 1e-4), upper = c(1000, Inf), control = ctl); p <- e$par }
      if (is.null(best) || e$value < best$value) best <- e }
    c(best$par["mu"], best$par["size"]) }
  assignInNamespace("fitNegBinom", f, "OUTRIDER") }
if (a[2] == "none") { ods <- fit(ods); ods <- computePvalues(ods); p <- pValue(ods); adj <- padj(ods)
  normalizationFactors(ods) <- outer(mcols(ods)$mu, sizeFactors(ods)) } else {
  ods <- if (a[2] == "pca") controlForConfounders(ods, q = as.integer(a[3]), implementation = "pca") else controlForConfounders(ods, q = as.integer(a[3]), control = ctl)
  if (a[2] == "pca") ods <- fit(ods); ods <- computePvalues(ods); p <- pValue(ods); adj <- padj(ods) }
ods <- computeZscores(ods); w <- function(n, x) write.table(x, paste0(a[6], n, ".tsv"), sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
options(digits = 17); mu <- if (is.null(mcols(ods)$mu)) rep(1, nrow(ods)) else mcols(ods)$mu; if (a[2] == "none") mu <- 1 + 0 * mu
w("sf", sizeFactors(ods)); w("c", normalizationFactors(ods)); w("gene", cbind(mu, theta(ods))); w("p", p); w("padj", adj); w("z", zScore(ods)); w("l2fc", assay(ods, "l2fc"))
w("norm", counts(ods, normalized = TRUE)); if (!is.null(metadata(ods)$loss)) w("loss", unname(metadata(ods)$loss))
r <- suppressWarnings(results(ods, padjCutoff = 0.05, round = FALSE)); w("res", as.data.frame(r)[, c("geneID", "sampleID", "padjust")])
