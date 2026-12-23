# ONCO-CHIP-001 oracle: runs the ORIGINAL Razavi et al. 2019 functions update_filter, delta_germ and label_bio_source
# (ndbrown6/MSK-GRAIL-TECHVAL, commit 4fa6d77e62bf66783a2a4ccab9378b68d53f10bd, files R/<function>.R in <dir>).
# The PGTKXGDNA posterior is the closed form I_{Dw/(Dw+k*Dc)}(ADw+1, ADc+1) of the joint model (no noise), k as US 11,961,589 Fig. 13.
# One patient per variant (30 patients), so the cohort rule "artifact" (recurrence > 5 %) stays inactive.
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
