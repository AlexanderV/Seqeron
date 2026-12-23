# Oracle for CharacterizeInvarFragmentSizes (ONCO-CTDNA-001, audit A3): the unmodified INVAR2 functions
# calculateSizeCharacteristics and main of R/3_outlier_suppression/sizeCharacterisation.R (nrlab-CRUK/INVAR2 6b9ecf36).
# Usage: Rscript ctdna_invar2_size_oracle.R <INVAR2 clone>
suppressPackageStartupMessages({library(dplyr); library(parallel); library(stringr)})
for (e in parse(file.path(commandArgs(TRUE)[1], "R/3_outlier_suppression/sizeCharacterisation.R")))
  if (is.call(e) && identical(e[[1]], as.name("<-"))) eval(e)
setwd(tempdir())
t <- expand.grid(i = 1:3, SAMPLE_ID = c("S1", "S2"), PATIENT_MUTATION_BELONGS_TO = c("P1", "P2"), stringsAsFactors = FALSE)
t$PATIENT <- ifelse(t$SAMPLE_ID == "S1", "P1", "P9")
t$CASE_OR_CONTROL <- ifelse(t$SAMPLE_ID == "S1", "case", "control_negative")
t$SIZE <- c(145L, 145L, 166L, 150L, 170L, 166L, 166L, 170L, 145L, 166L, 150L, 150L)
t$MUTANT <- c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE)
t$OUTLIER.PASS <- TRUE; t$OUTLIER.PASS[4] <- FALSE
t$BOTH_STRANDS.PASS <- TRUE; t$BOTH_STRANDS.PASS[8] <- FALSE
t$LOCUS_NOISE.PASS <- TRUE; t$LOCUS_NOISE.PASS[12] <- FALSE
print(t)
saveRDS(t, "m.rds")
main(list(MUTATIONS_TABLE_FILES = "m.rds", THREADS = 1L))
print(as.data.frame(readRDS("size_characterisation.all.rds")))
print(as.data.frame(readRDS("size_characterisation.rds")), digits = 17)
