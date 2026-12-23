# xpehh_scan

XP-EHH scan: ln(iHH1/iHH2) at every marker between two populations.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `xpehh_scan` |
| **Method ID** | `PopulationGeneticsAnalyzer.ScanXpEhh` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Sabeti et al. 2007 cross-population EHH, positive when population 1 has the longer haplotypes. `method=scikit_allel` (default): each population's whole-sample EHH (site-inclusive) is integrated to its own `minEhh` (scikit-allel `xpehh`); `exclude_chromosome` / `assume_shared` select the missing-allele treatment. `method=selscan`: both populations are integrated over the range where the pooled EHH exceeds the cutoff, the first EHH being the core homozygosity; sites monomorphic in the pooled sample are dropped first (null); missing alleles are rejected; natural log (selscan prints log10). Null where undefined (zero or non-finite iHH, EHH not decayed without `includeEdges`, gap above `maxGap`). scikit-allel returns +-infinity for a zero iHH; this tool returns null. Agreement: scikit_allel vs scikit-allel 1.3.13, 40 data sets, 833 values, max relative difference 2.8e-17; selscan vs selscan 3.2.0, 3 x 50 data sets, 2915 values, 4.4e-6 (printed precision).

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.SelectionScans.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.SelectionScans.cs) (`ScanXpEhh`)
- Algorithm doc: [Integrated_Haplotype_Score.md](../../../algorithms/Population_Genetics/Integrated_Haplotype_Score.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `haplotypes1` | string[] | Yes | Phased haplotypes of population 1 |
| `haplotypes2` | string[] | Yes | Phased haplotypes of population 2 (any number of chromosomes) |
| `positions` | integer[] | Yes | Strictly increasing marker positions shared by both |
| `method` | string | No | `scikit_allel` (default) or `selscan` |
| `minEhh` | number | No | EHH cutoff (default 0.05) |
| `includeEdges` | boolean | No | Integrate to the edge when EHH has not decayed (default false) |
| `gapScale` | number \| null | No | Gaps wider than this are rescaled (default 20000); null disables |
| `maxGap` | number \| null | No | Null result when a gap wider than this is crossed (default 200000); null disables |
| `maxExtend` | number \| null | No | Stop at the first marker at least this far from the core; null disables (default) |
| `mapPositions` | number[] \| null | No | Genetic-map positions to integrate over |
| `missingAlleleHandling` | string | No | scikit_allel only: `assume_shared` (default) or `exclude_chromosome` |
| `missingAlleles` | string | No | Characters read as missing (default ".?") |
| `isAccessible` | boolean[] \| null | No | Optional genome accessibility mask (scikit-allel `is_accessible`; `scikit_allel` method only): element i is the base at 1-based position i + 1, longer than the last position. Marker distances become the accessible fraction of each gap; `gapScale` is not applied. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | (number \| null)[] | One score per marker |

## Errors

| Code | Message |
|------|---------|
| 1001 | Lengths differ; positions not strictly increasing; unknown method or missingAlleleHandling; missing allele with method selscan; option out of range. |

## Examples

### Example 1: Two populations, scikit_allel, Mb map

```json
{"tool": "xpehh_scan", "arguments": {"haplotypes1": ["111111000001100111", "111110000001110111", "110110100000101010", "111110100000101010", "111111000001110111", "100011000000011010", "111100000001110101", "111100110000111010", "100011000000011010", "111110100000001010", "111111000001110111", "100011100000011010"], "haplotypes2": ["111111100011110111", "100011000000011010", "111110100000101010", "111111000011111101", "111111000101110111", "110111000001110111", "111010100010101010", "111100100000100110", "111111000001110111", "111111000000010111"], "positions": [10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128], "includeEdges": true, "mapPositions": [0.01, 0.011862, 0.013966999999999999, 0.015352, 0.017632, 0.018202, 0.021103, 0.051102999999999996, 0.05341, 0.054528999999999994, 0.056569999999999995, 0.058033999999999995, 0.059553999999999996, 0.061753999999999996, 0.06285199999999999, 0.065299, 0.066855, 0.068128]}}
```

Response: `{ "scores": [-0.2436949586074245, -0.27958329691880585, -0.2651039840495358, ...] }` scikit-allel `xpehh` returns the same values.

## Performance

- **Time Complexity:** O(N·L) per marker for N chromosomes and L markers to the decay point (rehh_scan, xpehh_scan: per marker, whole panel O(N·L²))
- **Space Complexity:** O(N·L)

## References

- Sabeti, P. C. et al. 2007. Genome-wide detection and characterization of positive selection in human populations. *Nature* 449:913-918.
- Miles, A. et al. scikit-allel `allel.xpehh`; Szpiech, Z. A. and Hernandez, R. D. 2014. selscan. *Mol Biol Evol* 31:2824-2827.

## See Also

- [ihs_from_haplotypes](ihs_from_haplotypes.md), [ehh_decay](ehh_decay.md)
