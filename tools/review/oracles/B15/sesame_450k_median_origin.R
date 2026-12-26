# R3-A12: origin of biolearn's data/sesame_450k_median.csv.
# Usage: Rscript sesame_450k_median_origin.R HM450.imputationDefault.rda biolearn_sesame_450k_median.csv
# The .rda is sesameData v1.17.1 (ExperimentHub EH8067) from
#   https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/sesameData/v1.17.1/HM450.imputationDefault.rda
# Prints how many biolearn rows equal round(Blood$median, 3) (observed 2026-12-26: 486425 / 486425, 2 NaN rows both NA).
a <- commandArgs(TRUE)
e <- new.env(); load(a[1], e)
b <- e$HM450.imputationDefault$Blood
bl <- read.csv(a[2])
m <- match(bl$Probe_ID, b$Probe_ID)
ok <- !is.na(bl$median)
cat("rows", nrow(bl), "matched", sum(!is.na(m)), "non-NaN", sum(ok), "\n")
cat("equal to round(Blood$median,3):", sum(abs(round(b$median[m][ok], 3) - bl$median[ok]) < 1e-9), "\n")
cat("blood sample count (cnt) values:", paste(unique(b$cnt), collapse = ","), "\n")
