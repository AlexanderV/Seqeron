# R4-A8: embedded sesame_epic_clock_medians.csv = round(EPIC.imputationDefault$Blood$median, 3) on the clock probes.
# Usage: Rscript sesame_epic_median_origin.R EPIC.imputationDefault.rda sesame_epic_clock_medians.csv [sesame_450k_clock_medians.csv]
# The .rda is sesameData v1.17.1 from
#   https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/sesameData/v1.17.1/EPIC.imputationDefault.rda
# Observed 2026-12-30: 1100 rows, 1100 matched, 1100 equal to round(Blood$median,3); cnt values 2000,1999;
# 450K-vs-EPIC mean |diff| 0.0196, max 0.357 over the 1100 shared clock CpGs.
a <- commandArgs(TRUE)
e <- new.env(); load(a[1], e)
b <- e$EPIC.imputationDefault$Blood
f <- read.csv(a[2], comment.char = "#")
m <- match(f$Probe_ID, b$Probe_ID)
cat("rows", nrow(f), "matched", sum(!is.na(m)), "\n")
cat("equal to round(Blood$median,3):", sum(abs(round(b$median[m], 3) - f$median) < 1e-9, na.rm = TRUE), "\n")
cat("blood sample count (cnt) values:", paste(unique(b$cnt), collapse = ","), "\n")
if (length(a) >= 3) {
  h <- read.csv(a[3], comment.char = "#")
  k <- match(f$Probe_ID, h$Probe_ID)
  d <- abs(f$median - h$median[k])
  cat("450K vs EPIC mean|diff|", mean(d), "max", max(d), "\n")
}
