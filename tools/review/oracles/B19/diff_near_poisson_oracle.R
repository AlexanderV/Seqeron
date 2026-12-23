# Dispersion trend of TRANS-DIFF-001 when many genes show no overdispersion: high counts, half of the genes Poisson. DESeq2 (Debian
# package r-bioc-deseq2, 1.42.0) is only run here; none of its code is used in Seqeron.
#
#   Rscript diff_near_poisson_oracle.R DIR           write 13 designs: DIR/<name>_<samples of condition 1>.in.tsv (genes x samples),
#                                                    DIR/<name>.r.tsv and DIR/<name>.max.tsv
#   Rscript diff_near_poisson_oracle.R locked        print the 60 genes of the unit test NearPoisson with the values of DESeq2: the
#                                                    design of 200 (100 seeds, 3 or 6 replicates) with the largest effect of the choice
#                                                    of the genes for the trend among those without early stops of the line search
#
# *.r.tsv are the values of DESeq2, *.max.tsv those of DESeq2 when its gene-wise dispersions are replaced by the maxima of their
# likelihood, uphill from the moment estimate, computed here with optimize(). The line search of DESeq2 often stops before the maximum
# of these flat likelihoods; how much higher the likelihood is there is printed. Columns: baseMean, log2FoldChange, SE, dispersion, p, padj (alpha 0.1), gene-wise
# dispersion, trend.
suppressMessages(library(DESeq2))

simulate <- function(seed, genes, replicates, dispersion) {
  set.seed(seed)
  mean <- 10^runif(genes, 3, 6)
  poisson <- runif(genes) < .5
  up <- 1 + .05 * (seq_len(2 * replicates) > replicates)
  counts <- t(sapply(seq_len(genes), function(i) {
    mu <- mean[i] * if (i %% 10 == 0) up else rep(1, 2 * replicates)
    if (poisson[i]) rpois(2 * replicates, mu) else rnbinom(2 * replicates, mu = mu, size = 1 / dispersion)
  }))
  storage.mode(counts) <- "integer"
  counts
}

log_likelihood <- function(counts, mu, alpha, x) {
  weights <- mu / (1 + alpha * mu)
  sum(dnbinom(counts, mu = mu, size = 1 / alpha, log = TRUE)) - .5 * log(det(t(x) %*% (weights * x)))
}

# The smaller of the moment estimates from the residuals of the group means and from the overall mean and variance (as PyDESeq2).
moment_estimate <- function(counts, size_factors, condition) {
  normalized <- counts / size_factors; fit <- pmax(ave(normalized, condition), 1); overall <- mean(normalized)
  min(sum(((normalized - fit)^2 - fit) / fit^2) / (length(counts) - 2), (var(normalized) - mean(1 / size_factors) * overall) / overall^2)
}

run <- function(counts, exact) {
  condition <- factor(rep(c("a", "b"), each = ncol(counts) / 2))
  data <- estimateSizeFactors(DESeqDataSetFromMatrix(counts, data.frame(condition), ~condition))
  data <- suppressMessages(estimateDispersionsGeneEst(data))
  if (exact) {
    x <- model.matrix(~condition); mu <- pmax(assays(data)$mu, .5); own <- mcols(data)$dispGeneEst
    step <- .25
    best <- sapply(seq_len(nrow(counts)), function(i) {
      f <- function(a) log_likelihood(counts[i, ], mu[i, ], exp(a), x)
      start <- moment_estimate(counts[i, ], sizeFactors(data), condition)
      # At the bound without a slope in ln(alpha) the gene stays there.
      if (start <= 1e-8 && f(log(1e-8) + 1e-3) - f(log(1e-8)) <= 1e-3 * 1e-5) return(1e-8)
      at <- log(min(max(start, 1e-8), 10)); repeat { # uphill to the next maximum
        next_at <- c(max(at - step, log(1e-8)), min(at + step, log(10)))
        k <- which.max(c(f(next_at[1]), f(next_at[2])))
        if (f(next_at[k]) <= f(at) || next_at[k] == at) break
        at <- next_at[k]
      }
      exp(optimize(f, c(max(at - step, log(1e-8)), min(at + step, log(10))), maximum = TRUE, tol = 1e-9)$maximum)
    })
    gain <- sapply(seq_len(nrow(counts)), function(i)
      log_likelihood(counts[i, ], mu[i, ], best[i], x) - log_likelihood(counts[i, ], mu[i, ], own[i], x))
    cat("# likelihood at the maximum minus at the value of DESeq2: smallest", min(gain), "above 1e-3 for", sum(gain > 1e-3), "of",
        length(gain), "genes, largest", max(gain), "\n", file = stderr())
    mcols(data)$dispGeneEst <- best
  }
  data <- suppressMessages(estimateDispersionsMAP(estimateDispersionsFit(data, quiet = TRUE), quiet = TRUE))
  data <- nbinomWaldTest(data, quiet = TRUE)
  trend <- dispersionFunction(data)
  cat("#", if (exact) "exact" else "DESeq2", attr(trend, "fitType"), attr(trend, "coefficients"), attr(trend, "dispPriorVar"), "\n",
      file = stderr())
  r <- results(data, alpha = .1)
  cbind(r$baseMean, r$log2FoldChange, r$lfcSE, dispersions(data), r$pvalue, r$padj, mcols(data)$dispGeneEst, mcols(data)$dispFit)
}

arguments <- commandArgs(TRUE)
if (arguments[1] == "locked") {
  counts <- simulate(138, 60, 6, 2e-5)
  values <- run(counts, FALSE)[, c(1:6, 8)]
  for (i in seq_len(nrow(counts))) cat(counts[i, ], "|", sapply(values[i, ], function(v) format(v, digits = 8)), "\n")
} else {
  for (seed in 1:13) {
    replicates <- c(3, 3, 4, 6)[1 + seed %% 4]
    counts <- simulate(seed, if (seed > 8) 300 else 1000, replicates, c(2e-5, 2e-4, 2e-3)[1 + seed %% 3])
    base <- sprintf("%s/poisson%02d_%d", arguments[1], seed, replicates)
    cat("#", basename(base), "\n", file = stderr())
    save <- function(values, name) write.table(values, paste0(base, name), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    save(counts, ".in.tsv")
    save(run(counts, FALSE), ".r.tsv")
    save(run(counts, TRUE), ".max.tsv")
  }
}
