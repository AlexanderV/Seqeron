# ONCO-MRD-001 oracle: pileup filters of the ORIGINAL INVAR2 scripts (nrlab-CRUK/INVAR2 6b9ecf36), run unmodified:
# R/1_parse/formatAndAnnotateMutations.R (depth, missing MQSB), then main() of R/1_parse/createMutationsTable.R (all other filters).
# Between the two, INVAR2 adds the COSMIC, 1000 Genomes and trinucleotide columns with a Python script; here they are given in the table below.
# Needs dplyr readr stringr assertthat optparse. usage: Rscript mrd_invar2_pileup_oracle.R <INVAR2 directory> <empty work directory>
suppressPackageStartupMessages({library(dplyr);library(readr);library(stringr);library(tibble)})
a <- commandArgs(TRUE); home <- normalizePath(a[1]); setwd(a[2]); Sys.setenv(INVAR_HOME = home)
# ID, sample, position, REF, ALT, DP, REF_F, ALT_F, REF_R, ALT_R, MQSB, COSMIC count, 1000 Genomes AF
rec <- tribble(~ID, ~S, ~POS, ~REF, ~ALT, ~DP, ~RF, ~AF, ~RR, ~AR, ~MQSB, ~COSMIC, ~KG,
  "pass",             "A", 100, "C", "T",  300, 150, 2, 140, 1, "0.9",    0, 0,
  "noAlt",            "A", 101, "C", ".",  300, 150, 0, 150, 0, "0.9",    0, 0,
  "mqsbMissing",      "A", 102, "C", "T",  300, 150, 2, 140, 1, ".",      0, 0,
  "mqsbAtLimit",      "A", 103, "C", "T",  300, 150, 2, 140, 1, "0.01",   0, 0,
  "mqsbAbove",        "A", 104, "C", "T",  300, 150, 2, 140, 1, "0.0101", 0, 0,
  "depth499",         "A", 105, "C", "T",  499, 250, 2, 240, 1, "0.9",    0, 0,
  "depth500",         "A", 106, "C", "T",  500, 250, 2, 240, 1, "0.9",    0, 0,
  "depth1499",        "A", 107, "C", "T", 1499, 750, 2, 740, 1, "0.9",    0, 0,
  "depth1500",        "A", 108, "C", "T", 1500, 750, 2, 740, 1, "0.9",    0, 0,
  "snp",              "A", 109, "C", "T",  300, 150, 2, 140, 1, "0.9",    0, 0.0002,
  "ref0",             "A", 110, "C", "T",   10,   0, 5,   0, 5, "0.9",    0, 0,
  "ref1",             "A", 111, "C", "T",   10,   1, 5,   0, 4, "0.9",    0, 0,
  "ref4",             "A", 112, "C", "T",   10,   2, 3,   2, 3, "0.9",    0, 0,
  "ref5",             "A", 113, "C", "T",   10,   2, 3,   3, 2, "0.9",    0, 0,
  "cosmicOffTarget",  "A", 114, "C", "T",  300, 150, 2, 140, 1, "0.9",    1, 0,
  "cosmicOnTarget",   "A", 200, "C", "T",  300, 150, 2, 140, 1, "0.9",    1, 0,
  "softMasked",       "A", 115, "c", "t",  300, 150, 2, 140, 1, "0.9",    0, 0,
  "depth1",           "A", 116, "C", ".",    1,   1, 0,   0, 0, "0.9",    0, 0,
  "depth2",           "A", 117, "C", ".",    2,   1, 0,   1, 0, "0.9",    0, 0,
  "tri1", "A", 300, "C", "T", 300, 150, 2, 140, 1, "0.9", 0, 0,   # three alternates, minor one 2 reads over two samples
  "tri2", "A", 300, "C", "A", 300, 150, 1, 140, 0, "0.9", 0, 0,
  "tri3", "B", 300, "C", "A", 300, 150, 1, 140, 0, "0.9", 0, 0,
  "tri4", "B", 300, "C", "G", 300, 150, 1, 140, 1, "0.9", 0, 0,
  "tri5", "C", 300, "C", ".", 300, 150, 0, 150, 0, "0.9", 0, 0,
  "min1", "A", 301, "C", "T", 300, 150, 2, 140, 1, "0.9", 0, 0,   # three alternates, minor one 1 read
  "min2", "B", 301, "C", "A", 300, 150, 4, 140, 4, "0.9", 0, 0,
  "min3", "C", 301, "C", "G", 300, 150, 1, 140, 0, "0.9", 0, 0,
  "two1", "A", 302, "C", "T", 320, 150, 9, 140, 9, "0.9", 0, 0,   # two alternates
  "two2", "B", 302, "C", "A", 320, 150, 9, 140, 9, "0.9", 0, 0,
  "fil1", "A", 303, "C", "T", 320, 150, 9, 140, 9, "0.9", 0, 0,   # third alternate removed by the record filters
  "fil2", "B", 303, "C", "A", 320, 150, 9, 140, 9, "0.9", 0, 0,
  "fil3", "C", 303, "C", "G", 320, 150, 9, 140, 9, "0.001", 0, 0)
prepare <- function(minDepth) {
  for (s in unique(rec$S)) { r <- rec %>% filter(S == s)
    pair <- function(ref, alt) ifelse(r$ALT == ".", ref, paste(ref, alt, sep = ","))
    write_tsv(tibble("chr1", r$POS, r$REF, r$ALT, r$DP, "x", pair(r$RF, r$AF), pair(r$RR, r$AR), r$MQSB), paste0(s, ".in"), col_names = FALSE)
    stopifnot(system2("Rscript", c("--vanilla", file.path(home, "R/1_parse/formatAndAnnotateMutations.R"), paste0(s, ".in"), paste0(s, ".mid"), minDepth, s)) == 0)
    read_tsv(paste0(s, ".mid"), col_types = "ciccicciiidc", progress = FALSE) %>%
      left_join(rec %>% transmute(SAMPLE_ID = S, POS, ALT, COSMIC_MUTATIONS = COSMIC, COSMIC_SNP = "F", `1KG_AF` = KG, TRINUCLEOTIDE = "ACG"), by = c("SAMPLE_ID", "POS", "ALT")) %>%
      select(CHROM, POS, REF, ALT, DP, DP4, REF_F, ALT_F, REF_R, ALT_R, MQSB, SAMPLE_ID, COSMIC_MUTATIONS, COSMIC_SNP, `1KG_AF`, TRINUCLEOTIDE) %>% write_tsv(paste0(s, ".tsv")) }
}
write_csv(tibble(CHROM = "chr1", POS = 200, REF = "C", ALT = "T", TUMOUR_AF = .4, PATIENT = "P"), "tumour.csv")
prepare(2)
for (e in parse(file.path(home, "R/1_parse/createMutationsTable.R"))) if (!grepl("^invisible", deparse(e)[1])) eval(e, globalenv())
run <- function(name, ...) { o <- modifyList(list(MUTATIONS_FILES = c("A.tsv", "B.tsv", "C.tsv"), TUMOUR_MUTATIONS_FILE = "tumour.csv", COSMIC_THRESHOLD = 0L, MQSB_THRESHOLD = .01,
    MAX_DEPTH = 1500L, MIN_REF_DEPTH = 5L, ALT_ALLELES_THRESHOLD = 3L, MINOR_ALT_ALLELES_THRESHOLD = 2L, THREADS = 1L), list(...))
  unlink("multiallelic_blacklist.tsv"); suppressMessages(main(o))
  kept <- readRDS("mutation_table.filtered.rds") %>% transmute(S = SAMPLE_ID, POS, ALT) %>% left_join(rec, by = c("S", "POS", "ALT"))
  cat(name, "kept:", rec$ID[rec$ID %in% kept$ID], "\n"); if (file.exists("multiallelic_blacklist.tsv")) cat("  blacklist:", readLines("multiallelic_blacklist.tsv")[-1], sep = "\n  ", "\n") }
run("SCRIPT_DEFAULTS")
run("PIPELINE_DEFAULTS", MAX_DEPTH = 500L, MIN_REF_DEPTH = 1L)
run("MINOR_1", MINOR_ALT_ALLELES_THRESHOLD = 1L)
run("ALLELES_2", ALT_ALLELES_THRESHOLD = 2L)
run("COSMIC_1", COSMIC_THRESHOLD = 1L)
