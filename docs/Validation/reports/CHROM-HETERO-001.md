# Validation Report: CHROM-HETERO-001 — Heterochromatin Regions

- **Validated:** 2026-12-23 (campaign B19, item A13) · **Area:** Chromosome · **Method:** `ChromosomeAnalyzer.FindHeterochromatinRegions`
- **Stage A:** FAIL before the review (class by position, threshold without source), PASS after: Saksouk et al. 2015; Altemose et al. 2022.
- **Stage B:** PASS. On CHM13v2.0 chromosomes 9, 19, 21, 22 and Y sensitivity / precision per base are 98.2 / 99.8 % for alpha satellite, 99.99 / 99.9 %
  for satellite 3 and at least 95 / 97 % for satellites 1A, 1B, 2 and beta satellite; gamma satellite 80 / 97 %.
- **State:** CLEAN. Limits: DNA evidence only; human references; three limits calibrated on CHM13, partly on the same chromosomes.

Details: [evidence](../../Evidence/CHROM-HETERO-001-Evidence.md), [algorithm](../../algorithms/Chromosome_Analysis/Heterochromatin_Regions.md).
