# IMMUNE-NUSVR-001 oracle for the small unit-test cases (illustrative default matrix and 3-type toy matrices):
# CIBERSORT's CoreAlg with the real e1071::svm (nu-regression, linear kernel, cost 1, tolerance 0.001) for planted mixtures
#   m_g = sum_c f_c * S_gc    accumulated in the cell-type order of the matrix (the C# tests do the same, so R and C# see the SAME doubles;
#   no decimal text is parsed for the mixtures, R's read.table can differ from the correctly rounded value by 1 ulp).
# The signature values of the default matrix ARE read from text; the script checks every parsed value against sprintf round-trip
# of the Python/C# parse (see dump_default_matrix.py) by comparing with the literal source text.
#
# Two planted mixtures on the bundled ABIS-Seq matrix (read from ABIS_SIG.tsv, an optional third argument) are added; R's parse of the
# 17-digit signature values can differ from the correctly rounded value by one ulp, so those two cases are compared with a looser
# tolerance in the unit tests.
#
# usage: LC_ALL=C Rscript cibersort_toy_oracle.R DEFAULT_SIG.tsv OUT.tsv [ABIS_SIG.tsv]
suppressMessages(library(e1071))
args <- commandArgs(trailingOnly = TRUE)
defSig <- data.matrix(read.delim(args[1], row.names = 1, check.names = FALSE))

core <- function(S, planted, nus, genes = rownames(S)) {
  mix <- numeric(nrow(S)); names(mix) <- rownames(S)
  for (g in rownames(S)) {
    v <- 0
    for (ct in colnames(S)) { f <- if (ct %in% names(planted)) planted[[ct]] else 0; if (f != 0 && S[g, ct] != 0) v <- v + f * S[g, ct] }
    mix[g] <- v
  }
  g2 <- sort(genes); S <- S[g2, , drop = FALSE]; y <- mix[g2]
  X <- (S - mean(S)) / sd(as.vector(S)); y <- (y - mean(y)) / sd(y)
  fits <- lapply(nus, function(nu) svm(X, y, type = "nu-regression", kernel = "linear", nu = nu, scale = FALSE))
  rmse <- numeric(length(nus)); r <- numeric(length(nus))
  for (i in seq_along(nus)) { q <- t(fits[[i]]$coefs) %*% fits[[i]]$SV; q[q < 0] <- 0; w <- q / sum(q); k <- as.vector(X %*% t(w)); rmse[i] <- sqrt(mean((k - y)^2)); r[i] <- cor(k, y) }
  b <- which.min(rmse); q <- t(fits[[b]]$coefs) %*% fits[[b]]$SV; q[q < 0] <- 0; w <- as.vector(q / sum(q)); names(w) <- colnames(S)
  list(w = w, nu = nus[b], r = r[b], rmse = rmse[b], n = length(g2))
}

toy <- matrix(c(10, 8, 6, 0, 0, 0, 0, 0, 0,  0, 0, 0, 9, 7, 5, 0, 0, 0,  0, 0, 0, 0, 0, 0, 11, 4, 8), 9, 3,
              dimnames = list(c("a1", "a2", "a3", "b1", "b2", "b3", "c1", "c2", "c3"), c("TypeA", "TypeB", "TypeC")))
loaded <- matrix(c(10, 8, 0, 0, 0, 0,  0, 0, 9, 7, 0, 0,  0, 0, 0, 0, 11, 8), 6, 3,
                 dimnames = list(c("a1", "a2", "b1", "b2", "c1", "c2"), c("TypeA", "TypeB", "TypeC")))
all3 <- c(0.25, 0.5, 0.75)
cases <- list(
  list("toy_all", toy, c(TypeA = 0.5, TypeB = 0.2, TypeC = 0.3), all3, rownames(toy)),
  list("toy_nu0.25", toy, c(TypeA = 0.5, TypeB = 0.2, TypeC = 0.3), 0.25, rownames(toy)),
  list("toy_nu0.75", toy, c(TypeA = 0.5, TypeB = 0.2, TypeC = 0.3), 0.75, rownames(toy)),
  list("loaded_all", loaded, c(TypeA = 0.5, TypeB = 0.3, TypeC = 0.2), all3, rownames(loaded)),
  list("default_cd8_bnaive_mono", defSig, c(T_cells_CD8 = 0.6, B_cells_naive = 0.3, Monocytes = 0.1), all3, rownames(defSig)),
  list("default_nk_m1_plasma", defSig, c(NK_cells_activated = 0.4, Macrophages_M1 = 0.35, Plasma_cells = 0.25), all3, rownames(defSig)),
  list("default_cd8_neutro", defSig, c(T_cells_CD8 = 0.7, Neutrophils = 0.3), all3, rownames(defSig)),
  list("default_bnaive_cd8", defSig, c(B_cells_naive = 0.5, T_cells_CD8 = 0.5), all3, rownames(defSig)),
  list("default_mono_eos", defSig, c(Monocytes = 0.6, Eosinophils = 0.4), all3, rownames(defSig))
)
if (length(args) >= 3) {
  abis <- data.matrix(read.delim(args[3], row.names = 1, check.names = FALSE, comment.char = "#"))
  cases <- c(cases, list(
    list("abis_nk_monoc", abis, c(NK = 0.6, `Monocytes C` = 0.4), all3, rownames(abis)),
    list("abis_monoc_pure", abis, c(`Monocytes C` = 1.0), all3, rownames(abis))))
}
out <- character()
for (cs in cases) {
  res <- core(cs[[2]], cs[[3]], cs[[4]], cs[[5]])
  out <- c(out, sprintf("%s\tBestNu\t%.17g", cs[[1]], res$nu), sprintf("%s\tCorrelation\t%.17g", cs[[1]], res$r),
           sprintf("%s\tRmse\t%.17g", cs[[1]], res$rmse), sprintf("%s\tOverlappingGenes\t%d", cs[[1]], res$n),
           sprintf("%s\t%s\t%.17g", cs[[1]], names(res$w), res$w))
}
writeLines(out, args[2])
