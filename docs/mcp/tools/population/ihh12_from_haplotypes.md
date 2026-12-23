# ihh12_from_haplotypes

iHH12: integrated EHH of the two most frequent haplotypes merged (selscan).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `ihh12_from_haplotypes` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateIhh12` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EHH12(k) = [sum C(n_h,2) - C(n1,2) - C(n2,2) + C(n1+n2,2)] / C(N,2) over all N chromosomes (the core allele is part of the haplotype), n1 >= n2 the two largest haplotype counts (Torres et al. 2018; Garud et al. 2015). EHH12 is 1 at the core and trapezoid-integrated on both sides with the iHS stopping rules (`minEhh`, gap scaling, `maxGap`, `maxExtend`). Null when EHH12 has not decayed before a chromosome end (unless `includeEdges`), a gap exceeds `maxGap`, or the MAF filter rejects the SNP. Missing alleles are rejected (selscan defines none). Agreement: 3 x 60 random data sets vs selscan 3.2.0 `--ihh12` (2661 values, max relative difference 5e-7 = printed precision; selscan measures `--pmap` distance in Mb).

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.SelectionScans.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.SelectionScans.cs) (`CalculateIhh12`)
- Algorithm doc: [Integrated_Haplotype_Score.md](../../../algorithms/Population_Genetics/Integrated_Haplotype_Score.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `haplotypes` | string[] | Yes | Phased haplotypes without missing alleles |
| `positions` | integer[] | Yes | Strictly increasing marker positions |
| `coreIndex` | integer | Yes | Focal SNP (0 or 1) |
| `minEhh` | number | No | EHH12 cutoff (default 0.05) |
| `includeEdges` | boolean | No | Integrate to the edge when EHH12 has not decayed (default false) |
| `minMaf` | number | No | MAF must exceed this (default 0.05) |
| `gapScale` | number \| null | No | Gaps wider than this are rescaled (default 20000); null disables |
| `maxGap` | number \| null | No | Null result when a gap wider than this is crossed (default 200000); null disables |
| `maxExtend` | number \| null | No | Stop at the first marker at least this far from the core (selscan default 1000000); null disables (default) |
| `mapPositions` | number[] \| null | No | Genetic-map positions to integrate over |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ihh12` | number \| null | Integrated EHH12 |
| `derivedAlleleFrequency` | number | Frequency of the 1 core allele |

## Errors

| Code | Message |
|------|---------|
| 1001 | Lengths differ; missing character; core not 0/1; positions not strictly increasing; option out of range. |

## Examples

### Example 1: Twelve haplotypes, marker 1, Mb map

```json
{"tool": "ihh12_from_haplotypes", "arguments": {"haplotypes": ["111111000001100111", "111110000001110111", "110110100000101010", "111110100000101010", "111111000001110111", "100011000000011010", "111100000001110101", "111100110000111010", "100011000000011010", "111110100000001010", "111111000001110111", "100011100000011010"], "positions": [10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128], "coreIndex": 1, "minMaf": 0.1, "includeEdges": true, "mapPositions": [0.01, 0.011862, 0.013966999999999999, 0.015352, 0.017632, 0.018202, 0.021103, 0.051102999999999996, 0.05341, 0.054528999999999994, 0.056569999999999995, 0.058033999999999995, 0.059553999999999996, 0.061753999999999996, 0.06285199999999999, 0.065299, 0.066855, 0.068128]}}
```

Response: `{ "ihh12": 0.0130124, ... }` selscan --ihh12 --pmap prints the same value.

## Performance

- **Time Complexity:** O(N·L) per marker for N chromosomes and L markers to the decay point (rehh_scan, xpehh_scan: per marker, whole panel O(N·L²))
- **Space Complexity:** O(N·L)

## References

- Torres, R., Szpiech, Z. A. and Hernandez, R. D. 2018. Human demographic history has amplified the effects of background selection across the genome. *PLoS Genet* 14:e1007387.
- Garud, N. R. et al. 2015. Recent selective sweeps in North American Drosophila melanogaster show signatures of soft sweeps. *PLoS Genet* 11:e1005004.

## See Also

- [ihs_from_haplotypes](ihs_from_haplotypes.md), [ehh_decay](ehh_decay.md)
