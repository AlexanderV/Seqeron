# R6-A5: exports plain-text tables from the authors' R data files.
# Usage: Rscript export_primary_r6.R <EpiMitClocks/data/dataETOC3.rda> <DunedinPoAm38/R/sysdata.rda> <CorticalClock/PredCorticalAge/Ref_DNAm_brain_values.rdat> <CorticalClockCoefs.txt> <out-dir>
a <- commandArgs(TRUE)
e <- new.env(); load(a[1], e); d <- e$dataETOC3.l
cat("dataETOC3.l:", length(d), "elements; epiTOC2 matrix", paste(dim(d[[2]]), collapse = "x"), "; epiTOC1 CpGs", length(d[[3]]), "\n")
write.csv(data.frame(cpg = rownames(d[[2]]), delta = d[[2]][, 1], beta0 = d[[2]][, 2]), file.path(a[5], "epitoc2_primary.csv"), row.names = FALSE, quote = FALSE)
writeLines(as.character(d[[3]]), file.path(a[5], "epitoc1_primary.txt"))
e2 <- new.env(); load(a[2], e2); m <- e2$mPOA_Models
n <- m$model_names[1]
write.table(rbind(data.frame(cpg = "(Intercept)", coef = m$model_intercept[[n]], mean = NA),
                  data.frame(cpg = m$model_probes[[n]], coef = m$model_weights[[n]], mean = m$model_means[[n]][m$model_probes[[n]]])),
            file.path(a[5], "poam38_primary.csv"), sep = ",", row.names = FALSE, quote = FALSE, na = "")
cat("PoAm models:", paste(m$model_names, collapse = ","), "\n")
e3 <- new.env(); load(a[3], e3); ref <- e3$ref
cf <- read.table(a[4], header = TRUE, stringsAsFactors = FALSE)
write.table(data.frame(cpg = cf$probe, coef = cf$coef, ref = ref[cf$probe]), file.path(a[5], "cortical_primary.csv"), sep = ",", row.names = FALSE, quote = FALSE)
cat("cortical coefs", nrow(cf), "with reference", sum(!is.na(ref[cf$probe])), "\n")
