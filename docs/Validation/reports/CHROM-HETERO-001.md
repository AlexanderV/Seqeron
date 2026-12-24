# Validation Report: CHROM-HETERO-001 — Heterochromatin Regions

- **Validated:** 2026-12-23 (campaign B19, items A13 and BB6) · **Area:** Chromosome · **Method:** `ChromosomeAnalyzer.FindHeterochromatinRegions`
- **Stage A:** FAIL before the review (class by position, threshold without source), PASS after: Saksouk et al. 2015; Altemose et al. 2022.
- **Stage B:** PASS. On 19 CHM13v2.0 chromosomes that were not used for calibration, sensitivity / precision per base are 98.5 / 99.9 % for alpha satellite,
  at least 94 / 98 % for beta and gamma satellite and satellites 1A, 2 and 3, 98 / 91 % for satellite 1B and 84 / 80 % for the other satellites (before BB6: 40 / 80 %).
- **State:** CLEAN. Limits: DNA evidence only; human references, partly derived from CHM13 itself; limits calibrated on CHM13 chromosomes 9, 19, 21, 22 and Y.

Details: [evidence](../../Evidence/CHROM-HETERO-001-Evidence.md), [algorithm](../../algorithms/Chromosome_Analysis/Heterochromatin_Regions.md).
