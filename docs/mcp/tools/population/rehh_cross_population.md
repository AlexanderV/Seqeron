# rehh_cross_population

Rsb or XP-EHH from two rehh scans, standardised, with p-values.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `rehh_cross_population` |
| **Method ID** | `PopulationGeneticsAnalyzer.CompareRehhPopulations` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Scans both populations as `rehh_scan` and merges the markers by position (rehh `ines2rsb` / `ies2xpehh`). `rsb` contrasts inES (Tang et al. 2007) and is centred on the median; `xpehh` contrasts iES (Sabeti et al. 2007) and is centred on the mean, both over the sample SD (N-1) of the finite log ratios; `pValue` = 2 Phi(-|score|). `minNhaplo` drops markers with fewer evaluated chromosomes. Null where an integral is zero or undefined. Agreement: ~120 random data sets vs rehh 3.2.3 (`ines2rsb`, `ies2xpehh`), agreement to 1e-9 relative.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.SelectionScans.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.RehhScan.cs) (`CompareRehhPopulations`)
- Algorithm doc: [Integrated_Haplotype_Score.md](../../../algorithms/Population_Genetics/Integrated_Haplotype_Score.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `haplotypes1` | string[] | Yes | Haplotypes of population 1, one string per chromosome |
| `positions1` | integer[] | Yes | Marker positions of population 1 (strictly increasing) |
| `haplotypes2` | string[] | Yes | Haplotypes of population 2, one string per chromosome |
| `positions2` | integer[] | Yes | Marker positions of population 2 (strictly increasing) |
| `statistic` | string | No | `rsb` (default) or `xpehh` |
| `phased` | boolean | No | true (default); false = consecutive pairs are individuals |
| `limEhh` | number | No | EHH(S) limit (0.05) |
| `scaleGap` | integer \| null | No | Gaps wider than this are integrated as this width; null (default) = no scaling |
| `maxGap` | integer \| null | No | Integration stops at a gap wider than this; null (default) = no limit |
| `minNhaplo` | integer \| null | No | Drop markers with fewer evaluated chromosomes than this (both alleles); null (default) = keep all |
| `discardIntegrationAtBorder` | boolean | No | Null integrals when a curve has not decayed at an edge (default true) |
| `missingAlleles` | string | No | Missing characters (".?") |
| `polarized` | boolean | No | Default true |
| `limEhhs` | number | No | EHHS limit; default = `limEhh` |
| `limHaplo` | integer | No | Default 2 |
| `limHomoHaplo` | integer | No | Default 2 |
| `interpolate` | boolean | No | Default true |
| `lowerEhhsYBound` | number | No | Lower y bound of the EHHS area; default = the EHHS limit |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `markers` | object[] | Per merged marker: position, unstandardized, score, pValue (null where undefined) |

## Errors

| Code | Message |
|------|---------|
| 1001 | As rehh_scan; unknown statistic; the populations share no marker. |

## Examples

### Example 1: Two populations, rsb

```json
{"tool": "rehh_cross_population", "arguments": {"haplotypes1": ["111111000001100111", "111110000001110111", "110110100000101010", "111110100000101010", "111111000001110111", "100011000000011010", "111100000001110101", "111100110000111010", "100011000000011010", "111110100000001010", "111111000001110111", "100011100000011010"], "positions1": [10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128], "haplotypes2": ["111111100011110111", "100011000000011010", "111110100000101010", "111111000011111101", "111111000101110111", "110111000001110111", "111010100010101010", "111100100000100110", "111111000001110111", "111111000000010111"], "positions2": [10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128], "discardIntegrationAtBorder": false}}
```

Response: `{ "markers": [ { "position": 10000, "unstandardized": -0.434644489783789, "score": -0.952496074166593, "pValue": ... } ] }` Same as rehh `scan_hh(discard_integration_at_border = FALSE)` followed by `ines2rsb`; with the default (true) a small panel returns nulls where a curve has not decayed.

## Performance

- **Time Complexity:** O(N·L) per marker for N chromosomes and L markers to the decay point (rehh_scan, xpehh_scan: per marker, whole panel O(N·L²))
- **Space Complexity:** O(N·L)

## References

- Tang, K., Thornton, K. R. and Stoneking, M. 2007. A new approach for using genome scans to detect recent positive selection in the human genome. *PLoS Biology* 5:e171.
- Sabeti, P. C. et al. 2007. *Nature* 449:913-918.
- Klassmann, A. and Gautier, M. 2022. *PLoS ONE* 17:e0262024.

## See Also

- [ihs_from_haplotypes](ihs_from_haplotypes.md), [ehh_decay](ehh_decay.md)
