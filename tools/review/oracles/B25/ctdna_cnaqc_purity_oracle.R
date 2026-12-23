# Oracle for ONCO-CTDNA-001 tumour fraction with multiplicity and copy number (A4).
# Usage: Rscript ctdna_cnaqc_purity_oracle.R <CNAqc clone>/R/equations.R   (caravagnalab/CNAqc d7fa3a28)
# Evaluates the unmodified CNAqc functions expected_vaf_fun and purity_estimation_fun.
for (e in parse(commandArgs(TRUE)[1]))
  if (is.call(e) && identical(e[[1]], as.name("=")) &&
      as.character(e[[2]])[1] %in% c("expected_vaf_fun", "purity_estimation_fun")) eval(e)
row <- function(v, m, M, k) cat(sprintf("v=%.17g m=%d M=%d mult=%d purity=%.17g back=%.17g\n", v, m, M, k,
  purity_estimation_fun(v, m, M, k), expected_vaf_fun(m, M, k, purity_estimation_fun(v, m, M, k))))
row(0.05, 1, 1, 1); row(0.05, 0, 1, 1); row(0.05, 1, 2, 1); row(0.05, 1, 2, 2)
row(0.05, 0, 2, 2); row(0.05, 2, 2, 1); row(0.05, 2, 2, 2); row(0.66, 1, 2, 2)
cat(sprintf("mean of (0.05; 1:1x1), (0.05; 2:1x2), (0.08; 2:2x1) = %.17g\n",
  mean(c(purity_estimation_fun(0.05,1,1,1), purity_estimation_fun(0.05,1,2,2), purity_estimation_fun(0.08,2,2,1)))))
