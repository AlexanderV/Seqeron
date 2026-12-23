# Validation Report: CHROM-GBAND-001 — G-Band Prediction

- **Validated:** 2026-12-23 (campaign B19, item A12) · **Area:** Chromosome · **Method:** `ChromosomeAnalyzer.PredictGBands`
- **Stage A:** FAIL before the review (no source), PASS after: Niimura & Gojobori 2002, PMC117385.
- **Stage B:** PASS. All 1370 bands of GRCh38 equal an independent implementation; 71.8 % dark/light agreement with UCSC cytoBand (50.1 % for
  shuffled sequence, kappa 0.43).
- **State:** CLEAN. Limits: no ISCN band names; human window sizes.

Details: [evidence](../../Evidence/CHROM-GBAND-001-Evidence.md), [algorithm](../../algorithms/Chromosome_Analysis/G_Band_Prediction.md).
