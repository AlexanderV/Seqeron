# ONCO-MRD-001 oracle: per-sample final call of the ORIGINAL INVAR2 R code (nrlab-CRUK/INVAR2 6b9ecf36, R/5_analysis/analysisCalculations.R:
# getIFPatientData -> adjustInvarScores, scaleInvarScores, cutPointGLRT). Needs dplyr stringr tidyr tibble assertthat OptimalCutpoints (1.1-5).
# usage: Rscript mrd_invar2_calls_oracle.R <INVAR2 directory>
suppressPackageStartupMessages({library(dplyr);library(stringr);library(tidyr);library(tibble);library(assertthat)})
d <- commandArgs(TRUE)[1]
for (e in parse(file.path(d, "R/5_analysis/analysisCalculations.R"))) if (is.call(e) && identical(e[[1]], as.name("<-"))) eval(e, globalenv())
# one row per sample x patient loci x iteration: IMAF, DP, mutant reads present, score without / with sizes
patients <- tribble(~SAMPLE_ID, ~IMAF, ~DP, ~MUT, ~NO, ~WITH,
  "S1", .004,   50000, TRUE,  .002,   .0031,
  "S2", .05,    70000, TRUE,  .01,    .012,
  "S3", 1e-6,   40000, TRUE,  .0004,  .0002,
  "S4", 0,      15000, FALSE, .0005,  .0007,
  "S5", .0008,  18000, TRUE,  .0008,  .0060,
  "S6", 1e-5,   12000, TRUE,  .00001, .00003)
controls <- tribble(~SAMPLE_ID, ~LOCI, ~ITERATION, ~IMAF, ~DP, ~MUT, ~NO, ~WITH,
  "S1", "P3", 1, 1e-5, 60000, TRUE,  .0002, .0001,
  "S1", "P3", 2, 1e-5, 60000, TRUE,  .0030, .0040,
  "S2", "P1", 1, .02,  60000, TRUE,  .9,    .9,
  "S3", "P1", 1, 1e-5, 60000, TRUE,  .0005, .0004,
  "S3", "P2", 1, 0,    30000, FALSE, .7,    .7,
  "S4", "P1", 1, 1e-5, 25000, TRUE,  .0009, .0002,
  "S4", "P5", 1, 1e-5, 20000, TRUE,  .8,    .8,
  "S5", "P1", 1, 1e-5, 45000, TRUE,  .00001, NA,
  "S6", "P1", 1, 1e-5, 45000, TRUE,  .0001, .0003,
  "S6", "P2", 1, 1e-5, 45000, TRUE,  0,     0)
long <- function(t) bind_rows(t %>% mutate(USING_SIZE = FALSE, INVAR_SCORE = NO), t %>% filter(!is.na(WITH)) %>% mutate(USING_SIZE = TRUE, INVAR_SCORE = WITH)) %>%
  mutate(PATIENT = str_replace(SAMPLE_ID, "S", "P"), PATIENT_MUTATION_BELONGS_TO = LOCI, PATIENT_SPECIFIC = PATIENT == LOCI, MUTANT_READS_PRESENT = MUT,
         LOCUS_NOISE.PASS = TRUE, BOTH_STRANDS.PASS = TRUE, OUTLIER.PASS = TRUE, CONTAMINATION_RISK.PASS = TRUE, MUTATED_READS_PER_LOCI = 1)
run <- function(name, p, c, minReads, maxAf) {
  t <- long(bind_rows(p %>% mutate(LOCI = str_replace(SAMPLE_ID, "S", "P"), ITERATION = 1), c))
  layout <- tibble(SAMPLE_ID = unique(t$SAMPLE_ID), CASE_OR_CONTROL = "case", SAMPLE_TYPE = "plasma", TIMEPOINT = "T1")
  invisible(capture.output(r <- getIFPatientData(t, layout, tibble(PATIENT = unique(t$PATIENT), MUTATIONS = 100), .95, minReads, maxAf)))
  s <- scaleInvarScores(adjustInvarScores(t, layout, .95), minReads, maxAf)
  cat(name, sprintf("cutoff no size %.17g (%.17g) with size %.17g (%.17g) controls %d", s$CUT_OFF.NO_SIZE$INVAR_SCORE_THRESHOLD, s$CUT_OFF.NO_SIZE$MAXIMUM_SPECIFICITY,
      s$CUT_OFF.WITH_SIZE$INVAR_SCORE_THRESHOLD, s$CUT_OFF.WITH_SIZE$MAXIMUM_SPECIFICITY, nrow(s$NON_SPECIFIC)), "\n")
  print(as.data.frame(r$IF_PATIENT_DATA %>% select(SAMPLE_ID, ADJUSTED_IMAF, ADJUSTED_INVAR_SCORE.NO_SIZE, ADJUSTED_INVAR_SCORE.WITH_SIZE, DETECTED.NO_SIZE,
      DETECTED.WITH_SIZE, SPECIFICITY.NO_SIZE, SPECIFICITY.WITH_SIZE, LOW_SENSITIVITY)), digits = 17)
}
run("DEFAULT", patients, controls, 20000, .01)
run("NO_CONTAMINATION_LIMIT", patients, controls, 20000, 1)
run("DEEP_PATIENTS", patients %>% filter(DP >= 40000), controls, 20000, .01)
