# R5-A7.3: exports the official DunedinPACE model (danbelsky/DunedinPACE R/sysdata.rda, object mPACE_Models) to CSV.
# Usage: Rscript export_dunedinpace.R sysdata.rda <outdir>   -> dp_weights.csv (probe,weight,model_mean), dp_gold.csv (probe,mean)
a <- commandArgs(TRUE); e <- new.env(); load(a[1], e); m <- e$mPACE_Models
write.table(data.frame(probe = m$model_probes$DunedinPACE, weight = sprintf("%.17g", m$model_weights$DunedinPACE),
  model_mean = sprintf("%.17g", m$model_means$DunedinPACE)), file.path(a[2], "dp_weights.csv"), sep = ",", row.names = FALSE, quote = FALSE)
write.table(data.frame(probe = m$gold_standard_probes$DunedinPACE, mean = sprintf("%.17g", m$gold_standard_means$DunedinPACE)),
  file.path(a[2], "dp_gold.csv"), sep = ",", row.names = FALSE, quote = FALSE)
cat("intercept", sprintf("%.17g", m$model_intercept$DunedinPACE), "\n")
