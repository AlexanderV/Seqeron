# Observation weights, factors per gene, poscounts size factors and shrunken contrasts of TRANS-DIFF-001 (TranscriptomeAnalyzer.
# FitCountModel, CountModel.ShrinkFoldChanges). DESeq2 (Debian package r-bioc-deseq2, 1.42.0) and apeglm (1.24.0) are only run here; none
# of their code is used in Seqeron.
#
#   python3 diff_design_oracle.py write DIR && Rscript diff_weights_oracle.R LIBRARY DIR
#
# LIBRARY holds apeglm, see diff_apeglm_oracle.R. With a third argument "fixture" it prints the tables of the unit tests for the design
# DIR/batch11 instead. Otherwise
# for every design DIR/<name>.counts.tsv writes, one row per gene:
#   <name>.w.tsv, <name>.nf.tsv   random weights in (0, 1] with the maximum 1 (a tenth of them below 0.01) and factors per gene
#   <name>.wt.tsv                 values of the model with these weights: baseMean, dispersion; log2FoldChange, SE, p, padj of the last
#                                 level of condition over a; the same of c over b; statistic, p, padj of the likelihood-ratio test;
#                                 log2FoldChange and SE of lfcShrink type "normal" and of type "apeglm" for the first comparison
#   <name>.gf.tsv                 the same with the factors per gene
#   <name>.pc.tsv                 the same with size factors of type "poscounts"; <name>.pc.sf.tsv: these factors
#   <name>.ct.tsv                 shrinkage of c over b: normal, apeglm after relevel; of c over the mean of a and b: normal (expanded
#                                 coefficients); each log2FoldChange and SE. Not for the kind cross
#   <name>.ct.prior.tsv           standard deviation of the normal prior of a level of condition; scale of the Cauchy prior
arguments <- commandArgs(TRUE)
.libPaths(c(arguments[1], .libPaths()))
suppressMessages({library(DESeq2); library(apeglm)})
formulas <- list(groups = ~condition, few = ~condition, many = ~condition, batch = ~batch + condition, age = ~age + condition,
                 cross = ~batch + condition + batch:condition)
reduced <- list(groups = ~1, few = ~1, many = ~1, batch = ~batch, age = ~age, cross = ~batch + condition)
quiet <- function(x) suppressWarnings(suppressMessages(x))
save <- function(values, file) write.table(format(values, digits = 12), file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
wald <- function(r) cbind(r$log2FoldChange, r$lfcSE, r$pvalue, r$padj)
# lfcShrink reads the original counts, whose replaced outliers the fitted model does not have.
used <- function(fitted) { if ("replaceCounts" %in% assayNames(fitted)) { k <- assay(fitted, "replaceCounts"); storage.mode(k) <- "integer"; counts(fitted) <- k }; fitted }

if (length(arguments) > 2) {
  base <- file.path(arguments[2], "batch11"); meta <- read.table(paste0(base, ".meta.tsv"), header = TRUE, stringsAsFactors = TRUE)
  k <- unname(as.matrix(read.table(paste0(base, ".counts.tsv")))); i <- row(k) - 1; j <- col(k) - 1
  show <- function(title, values) { cat("\n", title, "\n", sep = ""); cat(apply(values, 1, function(r) paste(signif(r, 8), collapse = " ")), sep = "\n") }
  # baseMean, dispersion; log2FoldChange, SE, p, padj of c over b; statistic of the likelihood-ratio test
  values <- function(data) {
    a <- quiet(DESeq(data, quiet = TRUE)); r <- results(a, contrast = c("condition", "c", "b"), alpha = .1)
    cbind(r$baseMean, dispersions(a), wald(r), results(quiet(DESeq(data, test = "LRT", reduced = ~batch, quiet = TRUE)))$stat)
  }
  w <- ((7 * i + 3 * j) %% 10 + 1) / 10 * ((3 * i + 5 * j) %% 17 != 0); w <- w / apply(w, 1, max)
  data <- quiet(DESeqDataSetFromMatrix(k, meta, ~batch + condition))
  weighted <- data; assays(weighted)[["weights"]] <- w; show("weights", values(weighted))
  factors <- data; normalizationFactors(factors) <- exp(.3 * sin(1.3 * i + 2.1 * j)); show("factors per gene", values(factors))
  k[j == (5 * i) %% 14] <- 0
  sparse <- quiet(estimateSizeFactors(DESeqDataSetFromMatrix(k, meta, ~batch + condition), type = "poscounts"))
  cat("\nposcounts\n", format(sizeFactors(sparse), digits = 15), "\n"); show("values with poscounts", values(sparse))
  quit()
}

for (file in sort(list.files(arguments[2], "\\.counts\\.tsv$", full.names = TRUE))) {
  base <- sub("\\.counts\\.tsv$", "", file); kind <- sub("[0-9]*$", "", basename(base))
  meta <- read.table(paste0(base, ".meta.tsv"), header = TRUE, stringsAsFactors = TRUE)
  k <- unname(as.matrix(read.table(file))); genes <- nrow(k); samples <- ncol(k)
  set.seed(sum(utf8ToInt(basename(base))))
  w <- matrix(sqrt(runif(genes * samples)), genes); small <- runif(length(w)) < .1; w[small] <- 10^runif(sum(small), -6, -2)
  w <- signif(w / apply(w, 1, max), 6)
  f <- matrix(exp(rnorm(genes * samples, 0, .3)), genes); f <- signif(f / exp(rowMeans(log(f))), 6)
  save(w, paste0(base, ".w.tsv")); save(f, paste0(base, ".nf.tsv"))

  data <- quiet(DESeqDataSetFromMatrix(k, meta, formulas[[kind]]))
  last <- if (kind == "cross") "b" else "c"; name <- paste0("condition_", last, "_vs_a")
  values <- function(data) {
    a <- quiet(DESeq(data, quiet = TRUE)); lrt <- quiet(DESeq(data, test = "LRT", reduced = reduced[[kind]], quiet = TRUE))
    first <- results(a, name = name, alpha = .1); second <- if (kind == "cross") first else results(a, contrast = c("condition", "c", "b"), alpha = .1)
    ratio <- results(lrt, alpha = .1)
    normal <- if (kind == "cross") list(log2FoldChange = NA, lfcSE = NA) else quiet(lfcShrink(used(a), coef = name, type = "normal", quiet = TRUE))
    cauchy <- tryCatch(quiet(lfcShrink(used(a), coef = name, type = "apeglm", quiet = TRUE)), # "non-finite value supplied by optim"
                       error = function(e) list(log2FoldChange = NA, lfcSE = NA))
    cbind(first$baseMean, dispersions(a), wald(first), wald(second), ratio$stat, ratio$pvalue, ratio$padj,
          normal$log2FoldChange, normal$lfcSE, cauchy$log2FoldChange, cauchy$lfcSE)
  }
  # results(contrast = ) uses the weights of the preceding gene after every gene without reads, so these genes are left out.
  counted <- rowSums(k) > 0; weighted <- data[counted, ]; assays(weighted)[["weights"]] <- w[counted, ]
  table <- matrix(NA, genes, 17); table[, 1] <- 0; table[counted, ] <- values(weighted); save(table, paste0(base, ".wt.tsv"))
  factors <- data; normalizationFactors(factors) <- f; save(values(factors), paste0(base, ".gf.tsv"))
  positive <- quiet(estimateSizeFactors(data, type = "poscounts")); save(sizeFactors(positive), paste0(base, ".pc.sf.tsv"))
  save(values(positive), paste0(base, ".pc.tsv"))
  if (kind == "cross") next

  a <- used(quiet(DESeq(data, quiet = TRUE)))
  normal <- quiet(lfcShrink(a, contrast = c("condition", "c", "b"), res = results(a, contrast = c("condition", "c", "b")), type = "normal", quiet = TRUE))
  prior <- priorInfo(normal)$betaPriorVar
  weights <- setNames(rep(0, length(prior)), names(prior)); weights[c("conditiona", "conditionb", "conditionc")] <- c(-.5, -.5, 1)
  mean <- quiet(lfcShrink(a, contrast = unname(weights), res = results(a), type = "normal", quiet = TRUE))
  colData(a)$condition <- relevel(a$condition, "b"); a <- quiet(nbinomWaldTest(a))
  cauchy <- quiet(lfcShrink(a, coef = "condition_c_vs_b", type = "apeglm", quiet = TRUE))
  save(cbind(normal$log2FoldChange, normal$lfcSE, cauchy$log2FoldChange, cauchy$lfcSE, mean$log2FoldChange, mean$lfcSE), paste0(base, ".ct.tsv"))
  save(c(sqrt(prior[["conditionc"]]), priorInfo(cauchy)$prior.control$prior.scale), paste0(base, ".ct.prior.tsv"))
  cat(basename(base), "\n")
}
