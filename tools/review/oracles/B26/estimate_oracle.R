# ONCO-IMMUNE-001 oracle: ESTIMATE single-sample enrichment scores (Yoshihara et al. 2013, Nat Commun 4:2612) in base R.
#
# An independent re-expression of the published algorithm (the ESTIMATE R package, GPL-2, function estimateScore():
# per-sample average-tie ranks scaled to 10000*rank/N, one running-sum walk per gene set, ES = sum of the walk,
# ESTIMATE score = stromal + immune, Affymetrix purity = cos(0.6049872018 + 0.0001467884 * score), NA when < 0).
# The package source was only READ (rdrr.io/rforge/estimate/src/R/estimateScore.R and the tidyestimate re-implementation,
# GPL >= 2); nothing of it is copied here.
#
# usage: LC_ALL=C Rscript estimate_oracle.R EXPR.tsv SETS.tsv OUT.tsv [TAU]
#   EXPR.tsv : first column = gene symbol (header "Gene"), one further column per sample
#   SETS.tsv : header "StromalSignature<TAB>ImmuneSignature", one gene per row (shorter column padded with empty cells)
#   OUT.tsv  : sample, StromalScore, ImmuneScore, ESTIMATEScore, TumorPurity, nStromalOverlap, nImmuneOverlap (17 digits)
args <- commandArgs(trailingOnly = TRUE)
tau <- if (length(args) >= 4) as.numeric(args[4]) else 0.25
expr <- read.delim(args[1], row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
expr <- expr[order(rownames(expr)), , drop = FALSE]    # tie order: gene symbol (run with LC_ALL=C = ordinal), as the C# port
sets <- read.delim(args[2], check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")
stromal <- sets[[1]][nzchar(sets[[1]])]
immune <- sets[[2]][nzchar(sets[[2]])]

enrichment <- function(v, set) {
  n <- length(v)
  rk <- 10000 * rank(v, ties.method = "average") / n         # sample rank normalisation
  ord <- order(rk, decreasing = TRUE)                          # ties keep the input order
  genes <- names(v)[ord]
  hit <- genes %in% set
  nh <- sum(hit); nm <- n - nh
  w <- abs(rk[ord])^tau
  p_hit <- ifelse(hit, w / sum(w[hit]), 0)
  p_miss <- ifelse(hit, 0, 1 / nm)
  sum(cumsum(p_hit) - cumsum(p_miss))                          # ES = area under the walk
}

out <- NULL
for (j in seq_len(ncol(expr))) {
  v <- setNames(as.numeric(expr[[j]]), rownames(expr))
  s <- enrichment(v, stromal); i <- enrichment(v, immune)
  est <- s + i
  pur <- cos(0.6049872018 + 0.0001467884 * est); if (pur < 0) pur <- NA
  out <- rbind(out, c(s, i, est, pur, sum(stromal %in% names(v)), sum(immune %in% names(v))))
}
rownames(out) <- colnames(expr)
colnames(out) <- c("StromalScore", "ImmuneScore", "ESTIMATEScore", "TumorPurity", "nStromalOverlap", "nImmuneOverlap")
write.table(format(out, digits = 17, scientific = TRUE), args[3], sep = "\t", quote = FALSE, col.names = NA)
