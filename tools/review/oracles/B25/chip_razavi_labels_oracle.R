# ONCO-CHIP-001 oracle: runs the ORIGINAL Razavi et al. 2019 functions update_filter, delta_germ and label_bio_source
# (ndbrown6/MSK-GRAIL-TECHVAL, commit 4fa6d77e62bf66783a2a4ccab9378b68d53f10bd, files R/<function>.R in <dir>).
# The PGTKXGDNA posterior is the closed form I_{Dw/(Dw+k*Dc)}(ADw+1, ADc+1) of the joint model (no noise), k as US 11,961,589 Fig. 13.
# One patient per variant (30 patients), so the cohort rule "artifact" (recurrence > 5 %) stays inactive in this first part.
# usage: Rscript chip_razavi_labels_oracle.R <dir>
suppressPackageStartupMessages({library(dplyr); library(stringr); library(tibble)})
d <- commandArgs(TRUE)[1]
for (f in c("update_filter", "delta_germ", "label_bio_source")) source(file.path(d, paste0(f, ".R")))
germline_alpha <- 0.15
data_frame <- tibble
m <- matrix(c(
  250,5000,240,5000,  250,5000,100,5000,  250,5000,1,5000,   5,3000,0,3000,    5,3000,0,800,
  20,4000,6,4000,     100,4000,25,4000,   100,4000,26,4000,  400,4000,45,4000, 400,4000,100,4000,
  50,199,0,1000,      50,200,0,1000,      900,2000,480,1000, 900,2000,150,999, 900,2000,151,1000,
  2000,5000,5,5000,   2000,5000,6,5000,   60,3000,4,3000,    60,3000,8,3000,   1600,4000,300,2500,
  50,2000,0,20,       30,6000,7,6000,     90,3000,20,3000,   90,3000,3,300,    12,2500,1,2500,
  0,1000,0,1000,      700,1000,0,1000,    40,1000,8,900,     300,3000,60,2500, 35,1500,5,1200), ncol = 4, byrow = TRUE)
v <- tibble(patient_id = sprintf("P%02d", seq_len(nrow(m))), loc = patient_id, ref_orig = "A",
            adnobaq = m[,1], dpnobaq = m[,2], adgdna = m[,3], dpgdna = m[,4], isedge = FALSE, is_nonsyn = TRUE, MSK = 0)
is_nonsyn <- TRUE
af <- v$adgdna / v$dpgdna; k <- ifelse(af >= 1/3, 3, 1.9 + 1.1 * af * 3)
v$p <- pbeta(v$dpgdna / (v$dpgdna + k * v$dpnobaq), v$adgdna + 1, v$adnobaq + 1)
v$filter <- suppressMessages(update_filter(rep("", nrow(v)), rep(100, nrow(v)), v$p, v$isedge, rep(0.8, nrow(v))))
r <- suppressMessages(label_bio_source(v))
for (i in seq_len(nrow(r))) with(r[i, ], cat(sprintf("%d,%d,%d,%d %s %s p=%.12f ratio=%.15g score=%.15g\n",
  adnobaq, dpnobaq, adgdna, dpgdna, category, bio_source, p, gratio, gzero)))

# Noise, synonymous, germline, biopsy and cohort labels (audit A9).
# analysis_source transcribes the bio_source case_when of R/0_exec_02_concordance_analysis.R (bam_read_count_cutoff = 2,
# R/0_exec_config.R): that script needs the unpublished cohort tables, so it cannot be run.
posterior <- function(adc, dpc, adw, dpw) {
  a <- adw / dpw; k <- ifelse(a >= 1/3, 3, 1.9 + 1.1 * a * 3)
  pbeta(dpw / (dpw + k * dpc), adw + 1, adc + 1)
}
analysis_source <- function(category, MSK, grail, alt_count) case_when(
  MSK == 1 & grail == 1 ~ "biopsy_matched", MSK == 1 & grail == 0 ~ "biopsy_only",
  category %in% c("artifact", "edge", "low_depth", "low_qual") ~ "noise", category %in% c("germline", "germlineish") ~ "germline",
  category %in% c("blood", "bloodier") ~ "WBC_matched", category == "somatic" & alt_count > 2 ~ "IMPACT-BAM_matched",
  category == "somatic" ~ "VUSo", TRUE ~ "other")
run <- function(v) {
  v$ref_orig <- "A"
  v$p <- with(v, posterior(adnobaq, dpnobaq, adgdna, dpgdna))
  v$filter <- suppressMessages(update_filter(rep("", nrow(v)), v$qual, v$p, v$isedge, rep(0.8, nrow(v))))
  r <- suppressMessages(label_bio_source(v))
  r$script <- analysis_source(r$category, r$MSK, r$grail, r$alt_count)
  r
}
rm(is_nonsyn)   # from here on a column

cat("-- annotated: adnobaq,dpnobaq,adgdna,dpgdna qual edge nonsyn MSK grail alt_count -> category label_bio_source script\n")
a <- read.table(text = "
250 5000   1 5000 100   TRUE  TRUE  0 1 0
 25  100   1 5000 100   TRUE  TRUE  0 1 0
 50  199   0 1000  10   FALSE TRUE  0 1 0
250 5000   1 5000  59.9 FALSE TRUE  0 1 0
250 5000   1 5000  60   FALSE TRUE  0 1 0
2500 5000 2500 5000 59  FALSE TRUE  0 1 0
2500 5000 2500 5000 100 FALSE FALSE 0 1 0
2500 5000 1500 5000 100 FALSE TRUE  0 1 0
5000 5000 4990 5000 100 FALSE TRUE  0 1 0
250 5000   1 5000 100   FALSE FALSE 0 1 0
250 5000 240 5000 100   FALSE FALSE 0 1 0
250 5000 240 5000 100   FALSE TRUE  1 1 0
250 5000   1 5000 100   FALSE TRUE  1 1 9
250 5000   1 5000 100   FALSE TRUE  1 0 9
250 5000   1 5000 100   FALSE FALSE 1 1 0
  5 3000   0  800 100   FALSE TRUE  1 1 0
250 5000   1 5000 100   TRUE  TRUE  1 1 0
2500 5000 2500 5000 100 FALSE TRUE  1 1 0
250 5000   1 5000 100   FALSE TRUE  0 1 2
250 5000   1 5000 100   FALSE TRUE  0 1 3
250 5000 240 5000 100   FALSE TRUE  0 1 3
250 5000 100 5000 100   FALSE TRUE  0 1 3
",
  col.names = c("adnobaq", "dpnobaq", "adgdna", "dpgdna", "qual", "isedge", "is_nonsyn", "MSK", "grail", "alt_count"))
a <- as_tibble(a); a$patient_id <- a$loc <- sprintf("P%02d", seq_len(nrow(a)))   # 22 patients: 1/22 < 5 %, no artifact
r <- run(a)
for (i in seq_len(nrow(r))) with(r[i, ], cat(sprintf("%d,%d,%d,%d %g %s %s %d %d %d -> %s %s %s\n", adnobaq, dpnobaq, adgdna, dpgdna,
  qual, isedge, is_nonsyn, MSK, grail, alt_count, category, bio_source, script)))

cohort <- function(text, n) {   # loc patient adnobaq dpnobaq adgdna dpgdna qual isedge is_nonsyn MSK; padded to n patients with unique variants
  v <- as_tibble(read.table(text = text, col.names = c("loc", "patient_id", "adnobaq", "dpnobaq", "adgdna", "dpgdna", "qual", "isedge", "is_nonsyn", "MSK")))
  for (i in setdiff(seq_len(n), v$patient_id))
    v <- add_row(v, loc = 1000L + i, patient_id = i, adnobaq = 250L, dpnobaq = 5000L, adgdna = 1L, dpgdna = 5000L, qual = 100, isedge = FALSE, is_nonsyn = TRUE, MSK = 0L)
  v$grail <- 1; v$alt_count <- 0
  r <- run(v)
  r <- suppressMessages(left_join(r, r %>% group_by(loc) %>% summarize(q = delta_germ(adgdna / (dpgdna + 0.5)), g = sum(grepl("GDNA", filter)) / n)))
  stopifnot(n_distinct(r$patient_id) == n)
  for (i in which(r$loc < 1000)) with(r[i, ], cat(sprintf("n=%d loc=%d P%d %d,%d,%d,%d %g %s %s %d -> %s %s %s q=%.15g gf=%.15g\n", n, loc, patient_id,
    adnobaq, dpnobaq, adgdna, dpgdna, qual, isedge, is_nonsyn, MSK, category, bio_source, script, q, g)))
}
cat("-- cohort\n")
cohort("
1  1 250 5000 240 5000 100 FALSE TRUE 0
1  2 100 4000  95 4000 100 FALSE TRUE 1
1  3 250 5000   1 5000 100 FALSE TRUE 0
2  1 250 5000 240 5000 100 FALSE TRUE 0
2  4 250 5000   1 5000 100 FALSE TRUE 0
3  5 2500 5000 2400 5000 100 FALSE TRUE 0
3  6 2500 5000 2600 5000 100 FALSE TRUE 0
3  7 5000 5000 4950 5000 100 FALSE TRUE 0
4  8 2500 5000 2500 5000 100 FALSE TRUE 0
4  9 2500 5000 1500 5000 100 FALSE TRUE 0
5 10 2500 5000 2500 5000 100 FALSE TRUE 0
5 11 2500 5000 2500 5000 100 FALSE TRUE 0
5 12 2500 5000 2500 5000 100 FALSE TRUE 0
5 13 2500 5000 2500 5000 100 FALSE TRUE 0
5 14 2500 5000 2500 5000 100 FALSE TRUE 0
5 15 2500 5000 1700 5000 100 FALSE TRUE 0
6 16 250 5000   1 5000 100 FALSE TRUE 0
6 17 250 5000   1 5000 100 FALSE TRUE 0
6 18 250 5000   1 5000 100 FALSE TRUE 0
7 19 250 5000 240 5000  10 FALSE TRUE 0
7 20 250 5000 240 5000 100 TRUE  TRUE 0
7 21 250 5000   1 5000 100 FALSE FALSE 0
8 22 2500 5000 2500 5000 100 FALSE TRUE 0
8 23   5 3000   0  800 100 FALSE TRUE 0
8 24   5 3000   0  800 100 FALSE TRUE 0
", 25)
for (n in 19:20) cohort("1 1 250 5000 240 5000 100 FALSE TRUE 0", n)
cohort("1 1 250 5000 240 5000 100 FALSE TRUE 0
1 2 250 5000 240 5000 100 FALSE TRUE 0", 40)
