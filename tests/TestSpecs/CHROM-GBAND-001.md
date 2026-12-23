# Test Specification: CHROM-GBAND-001

**Test Unit ID:** CHROM-GBAND-001
**Area:** Chromosome
**Algorithm:** G-band prediction (in silico chromosome staining)
**Status:** Reviewed 2026-12 (campaign B19)
**Last Updated:** 2026-12-23

Method: `ChromosomeAnalyzer.PredictGBands`. Tests: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_GBands_Tests.cs`.
Source: Niimura & Gojobori 2002 (PMC117385). Real data: GC content of the 10-kb steps of GRCh38 chr18; UCSC cytoBand.

| Group | Expected | Basis |
|-------|----------|-------|
| chr18, scale 1:100 | 33 bands with borders, names, stains, GC content | `gband_profile.py` (independent implementation) |
| chr18 against cytoBand | 5891 of 7428 steps agree (79.3 %) | `gband_profile.py` |
| 45 % GC beside 60 % and beside 30 % | dark, light | definition |
| Intensity at 20-55 % GC | nearest of 36.5, 38.0, 40.3, 41.8 % | published means |
| Names | counted outwards from the centromere on both arms; mirrored arms give mirrored bands | ISCN direction |
| Centromere unknown, terminal, point, interval | no names; q only; no `acen`; `acen` | contract |
| Gap longer than the local window | not called | contract |
| Empty, all N, sequence inside both windows | no bands | contract |
| Invalid window, step (0) or centromere | exception; no endless loop | contract |
