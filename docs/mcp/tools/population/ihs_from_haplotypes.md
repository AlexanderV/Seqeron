# ihs_from_haplotypes

Unstandardized iHS at a focal SNP from phased haplotypes, with missing alleles.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `ihs_from_haplotypes` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateIHS` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Tracks EHH outward from the focal SNP for the ancestral (`0`) and derived (`1`) core alleles, integrates each curve by the trapezoid rule against `positions` (or `mapPositions`) up to the first marker where EHH ≤ `minEhh`, and returns `ln(iHH_A / iHH_D)` (Voight et al. 2006; negative = longer haplotypes on the derived allele). Voight's rules apply: null when EHH has not decayed before a chromosome end (unless `includeEdges`), when a gap wider than `maxGap` is crossed, when the minor allele frequency is not above `minMaf`, or when fewer than two chromosomes carry an allele; gaps wider than `gapScale` are rescaled. Characters of `missingAlleles` (default `.` and `?`) are missing calls: `assume_shared` (default; scikit-allel `ihs`) keeps a pair sharing across a missing allele; `exclude_chromosome` (rehh `calc_ehh`) removes the chromosome from its haplotype group there. A chromosome with a missing core allele belongs to neither group. The sign is the opposite of `integrated_haplotype_score` (selscan / scikit-allel: ln(iHH_D/iHH_A)). Agreement: assume_shared 4493 scores vs scikit-allel 1.3.13 max |Δ| 4.4e-16 (all NaN positions equal); exclude_chromosome EHH curves vs rehh 3.2.3 max |Δ| 5e-16.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs) (`CalculateIHS`)
- Algorithm doc: [Integrated_Haplotype_Score.md](../../../algorithms/Population_Genetics/Integrated_Haplotype_Score.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `haplotypes` | string[] | Yes | One phased haplotype per chromosome, one character per marker |
| `positions` | integer[] | Yes | Strictly increasing marker positions |
| `coreIndex` | integer | Yes | Focal SNP |
| `minEhh` | number | No | EHH cutoff (default 0.05) |
| `includeEdges` | boolean | No | Integrate to the edge when EHH has not decayed (default false) |
| `minMaf` | number | No | MAF must exceed this (default 0.05) |
| `gapScale` | number \| null | No | Gaps wider than this are rescaled (default 20000); null disables |
| `maxGap` | number \| null | No | Null result when a gap wider than this is crossed (default 200000); null disables |
| `mapPositions` | number[] \| null | No | Genetic-map positions to integrate over |
| `missingAlleleHandling` | string | No | `assume_shared` (default) or `exclude_chromosome` |
| `missingAlleles` | string | No | Missing characters (default `".?"`; not `0`/`1`) |
| `isAccessible` | boolean[] \| null | No | Optional genome accessibility mask (scikit-allel `is_accessible`): element i is the base at 1-based position i + 1, longer than the last position. Marker distances become the accessible fraction of each gap; `gapScale` is not applied, `maxGap` still tests the physical gap. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `unstandardizedIhs` | number \| null | ln(iHH_A / iHH_D) |
| `ihhAncestral`, `ihhDerived` | number \| null | Integrated areas |
| `derivedAlleleFrequency` | number | Derived-allele frequency among chromosomes with a known core allele |

## Errors

| Code | Message |
|------|---------|
| 1001 | Haplotype lengths differ from positions; positions not strictly increasing; core allele not 0/1/missing; core monomorphic; unknown missingAlleleHandling; option out of range. |

## Examples

### Example 1: Eight haplotypes with missing calls

```json
{ "tool": "ihs_from_haplotypes", "arguments": { "haplotypes": ["00101010100111", "10000110001110", "111101.1100101", "01110011011111", "1.1110.0000010", "1011.10011.11.", "00100001111001", "10.00011101101"], "positions": [5000, 9000, 9500, 13500, 14000, 16000, 16500, 18500, 19000, 19500, 23500, 25500, 26000, 27000], "coreIndex": 6, "minMaf": 0, "includeEdges": true } }
```

Response: `{ "unstandardizedIhs": -0.6931471805599453, "ihhAncestral": 1250, "ihhDerived": 2500, "derivedAlleleFrequency": 0.6666666666666666 }` (scikit-allel `ihs` gives +0.6931471805599453 at this marker, its sign being ln(iHH_D/iHH_A)).

## Performance

- **Time Complexity:** O(n·L) per focal SNP (assume_shared with a missing allele: O(n²·L))
- **Space Complexity:** O(n²) worst case

## References

- Voight, B. F. et al. 2006. A map of recent positive selection in the human genome. *PLoS Biology* 4:e72.
- Miles, A. et al. scikit-allel `ihs`; Gautier, M. and Vitalis, R. 2012. rehh. *Bioinformatics* 28:1176–1177.

## See Also

- [ehh_decay](ehh_decay.md), [integrated_haplotype_score](integrated_haplotype_score.md)
