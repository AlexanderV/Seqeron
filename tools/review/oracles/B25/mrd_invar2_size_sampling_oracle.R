# ONCO-MRD-001 oracle: fragment-size sampling of the ORIGINAL INVAR2 code (nrlab-CRUK/INVAR2 6b9ecf36): equaliseSizeCounts, sampleFragments,
# resample (R/2_size_annotation/sizeAnnotation.R), arrangeMutationTableForExport (R/shared/common.R) and the two statements of doMain
# (R/4_detection/generalisedLikelihoodRatioTest.R) that keep one read per molecule, taken from the parsed source.
# INVAR2 sets no seed: compared are the reads that do not depend on it, and the selection frequencies over many seeds.
# Needs dplyr stringr tibble assertthat. usage: Rscript mrd_invar2_size_sampling_oracle.R <INVAR2 directory>
suppressPackageStartupMessages({library(dplyr);library(stringr);library(tibble);library(assertthat);library(parallel)})
d <- commandArgs(TRUE)[1]
defs <- function(f) for (e in parse(file.path(d, f))) if (is.call(e) && identical(e[[1]], as.name("<-"))) eval(e, globalenv())
defs("R/shared/common.R"); defs("R/2_size_annotation/sizeAnnotation.R")
defs("R/4_detection/generalisedLikelihoodRatioTest.R")
halve <- NULL
for (e in as.list(body(doMain))) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("mutationsTable.perMolecule"))) halve <- e
loci <- function(pos, alt, ref, chrom = "chr1") tibble(SAMPLE_ID = "S", PATIENT = "P", PATIENT_MUTATION_BELONGS_TO = "P", CHROM = chrom, POS = pos, REF = "C", ALT = "T", TRINUCLEOTIDE = "ACG",
  ALT_F = alt, ALT_R = 0L, REF_F = ref, REF_R = 0L, UNIQUE_POS = str_c(chrom, pos, sep = ":"))
frag <- function(pos, mutant, size, chrom = "chr1") tibble(UNIQUE_POS = str_c(chrom, pos, sep = ":"), MUTANT = mutant, SIZE = size)
show <- function(n, t) { t <- t %>% arrangeMutationTableForExport(); cat(n, "reads", nrow(t), ":", str_c(t$UNIQUE_POS, ifelse(t$MUTANT, "M", "w"), t$SIZE), "\n")
  mutationsTable <- t; eval(halve); cat("  one per molecule:", str_c(mutationsTable.perMolecule$UNIQUE_POS, ifelse(mutationsTable.perMolecule$MUTANT, "M", "w"), mutationsTable.perMolecule$SIZE), "\n") }
# equal counts (no sampling); depth 0 with fragments; fragments missing for a covered allele; position not in the table; sort order of positions and ties
l <- bind_rows(loci(900L, 2L, 3L), loci(1000L, 0L, 4L), loci(950L, 2L, 1L), loci(20L, 1L, 2L, "chr10"))
f <- bind_rows(frag(900, TRUE, c(150, 140)), frag(900, FALSE, c(170, 150, 165)), frag(1000, TRUE, 99), frag(1000, FALSE, c(180, 160, 170, 160)),
  frag(950, FALSE, 200), frag(20, TRUE, 145, "chr10"), frag(20, FALSE, c(145, 190), "chr10"), frag(77, FALSE, 111))
suppressMessages(show("FIXED", equaliseSizeCounts(l, f)))
# frequencies: 3 of 10 without replacement; 12 of 4 with replacement
n <- 20000; set.seed(1); down <- replicate(n, resample(tibble(SIZE = 101:110), 3)$SIZE); up <- replicate(n, resample(tibble(SIZE = 101:104), 12)$SIZE)
cat("DOWN distinct", all(apply(down, 2, anyDuplicated) == 0), "share per size", sprintf("%.4f", table(down) / n), "\n")
cat("UP share per size", sprintf("%.4f", table(up) / n), "variance of the count of one size", sprintf("%.4f", var(colSums(up == 101))), "\n")
cat("DOWN pair 101+102 together", sprintf("%.4f", mean(colSums(down == 101) & colSums(down == 102))), "\n")
