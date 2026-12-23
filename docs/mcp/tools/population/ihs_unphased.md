# ihs_unphased

Unphased iHS at a focal SNP from multilocus genotypes (selscan MLG).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `ihs_unphased` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateUnphasedIHS` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Groups individuals by identical 0/1/2 genotype strings from the focal SNP (selscan `--ihs --unphased`, Szpiech & Hernandez 2014). EHH of a genotype class is the within-class probability that two individuals share a genotype group; iHH0 and iHH2 integrate the homozygous classes to `minEhh`, ciHH0 / ciHH2 the complements over the whole run. Score = `ln(iHH2/ciHH2)` or `-ln(iHH0/ciHH0)`, whichever is the positive-side winner (natural log; selscan prints log10). Null when the SNP fails the MAF filter (`minor < minMaf*2N`), a genotype class is monomorphic, heterozygotes exceed `1-minMaf`, an area is zero, EHH has not decayed before a chromosome end (unless `includeEdges`), or a gap wider than `maxGap` is crossed. Agreement: 3 x 60 random data sets vs selscan 3.2.0 `--unphased` (3698 finite scores, identical skipped markers), max |Δ| 1.1e-5 = printed precision.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.SelectionScans.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.SelectionScans.cs) (`CalculateUnphasedIHS`)
- Algorithm doc: [Integrated_Haplotype_Score.md](../../../algorithms/Population_Genetics/Integrated_Haplotype_Score.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genotypes` | string[] | Yes | One genotype string per individual; characters 0, 1, 2 (derived copies) |
| `positions` | integer[] | Yes | Strictly increasing marker positions |
| `coreIndex` | integer | Yes | Focal SNP |
| `minEhh` | number | No | EHH cutoff (default 0.05) |
| `includeEdges` | boolean | No | Integrate to the edge when EHH has not decayed (default false) |
| `minMaf` | number | No | Minimum minor allele frequency (default 0.05) |
| `gapScale` | number \| null | No | Gaps wider than this are rescaled (default 20000); null disables |
| `maxGap` | number \| null | No | Null result when a gap wider than this is crossed (default 200000); null disables |
| `maxExtend` | number \| null | No | Stop at the first marker at least this far from the core (default 1000000); null disables |
| `mapPositions` | number[] \| null | No | Genetic-map positions to integrate over |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | number \| null | ln-score (natural log) |
| `ihhDerived, ihhAncestral, cihhDerived, cihhAncestral` | number \| null | Integrated areas iHH2, iHH0, ciHH2, ciHH0 |
| `derivedAlleleFrequency` | number | Genotype sum / 2N |

## Errors

| Code | Message |
|------|---------|
| 1001 | Genotype lengths differ from positions; characters other than 0/1/2; positions not strictly increasing; coreIndex or option out of range. |

## Examples

### Example 1: Six individuals, selscan --pmap map

```json
{"tool": "ihs_unphased", "arguments": {"genotypes": ["222221000002210222", "221220200000202020", "211122000001121121", "222200110001221111", "211121100000012020", "211122100001121121"], "positions": [10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128], "coreIndex": 1, "minMaf": 0.1, "includeEdges": true, "mapPositions": [0.01, 0.011862, 0.013966999999999999, 0.015352, 0.017632, 0.018202, 0.021103, 0.051102999999999996, 0.05341, 0.054528999999999994, 0.056569999999999995, 0.058033999999999995, 0.059553999999999996, 0.061753999999999996, 0.06285199999999999, 0.065299, 0.066855, 0.068128]}}
```

Response: `{ "score": 0.5786695674756127, ... }` selscan prints 0.251313 (log10).

## Performance

- **Time Complexity:** O(N·L) per marker for N chromosomes and L markers to the decay point (rehh_scan, xpehh_scan: per marker, whole panel O(N·L²))
- **Space Complexity:** O(N·L)

## References

- Szpiech, Z. A. and Hernandez, R. D. 2014. selscan. *Mol Biol Evol* 31:2824-2827.
- Szpiech, Z. A. et al. 2021. Application of a novel haplotype-based scan for local adaptation to study high-altitude adaptation in rhesus macaques. *Evol Lett* 5:408-421 (unphased iHS).
- Voight, B. F. et al. 2006. *PLoS Biology* 4:e72.

## See Also

- [ihs_from_haplotypes](ihs_from_haplotypes.md), [ehh_decay](ehh_decay.md)
