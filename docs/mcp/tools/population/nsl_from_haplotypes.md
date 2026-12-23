# nsl_from_haplotypes

nSL (number of segregating sites by length) at a focal SNP from phased haplotypes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `nsl_from_haplotypes` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateNsl` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Two definitions (`convention`). `scikit_allel` (default; Ferrer-Admetlla et al. 2014): SL is the mean, over pairs of chromosomes carrying a core allele, of the number of consecutive SNPs the pair shares around the core (no EHH cutoff, no gap handling, up to the chromosome ends; the core counts once per direction, so SL = 2 + sum of EHH over the SNPs on each side). A missing allele keeps a pair sharing. `selscan` (selscan 3.2.0 `--nsl`; needs `positions`): the trapezoid integral of each core allele's EHH curve against the SNP index, where a step across a gap wider than `gapScale` counts `gapScale/gap`; it stops after `maxExtend` SNPs on each side or when every chromosome is unique, with no EHH cutoff. SNPs whose minor allele count is below `minMaf`·N are removed from the panel first (`keepLowFreq` keeps them; the focal SNP is always tested), so a neighbour filtered out shortens the window by one SNP. Null when the integration reaches the chromosome end first (unless `includeEdges`, selscan `--trunc-ok`), crosses a gap wider than `maxGap`, or an allele has a single chromosome. The data must be `0`/`1` only. Score = `ln(SL_derived / SL_ancestral)` (selscan prints log10), the opposite sign to `ihs_from_haplotypes`. Null when fewer than two chromosomes carry an allele or the minor allele frequency is not above `minMaf` (selscan convention: MAF = `minMaf` is kept). Agreement: `scikit_allel` 60 random data sets with up to 5 % missing alleles vs scikit-allel 1.3.13 (1464 values, max |Δ| 1.9e-15, identical NaN); `selscan` 4 x 40-120 random data sets with random `--maf`, `--keep-low-freq`, `--trunc-ok`, `--max-extend-nsl`, `--gap-scale`, `--max-gap` vs selscan 3.2.0 (13,600 finite scores, identical skipped markers, relative difference 4.9e-6 = printed digits). The two definitions differ by end effects (half a step per side at the stopping marker) and are not interchangeable.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.SelectionScans.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.SelectionScans.cs) (`CalculateNsl`)
- Algorithm doc: [Integrated_Haplotype_Score.md](../../../algorithms/Population_Genetics/Integrated_Haplotype_Score.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `haplotypes` | string[] | Yes | Phased haplotypes, one string per chromosome |
| `coreIndex` | integer | Yes | Focal SNP |
| `minMaf` | number | No | Null unless MAF exceeds this (default 0.05; 0 reproduces scikit-allel); selscan: `--maf`, MAF = `minMaf` is kept |
| `missingAlleles` | string | No | Missing characters (default ".?"); the selscan convention accepts none |
| `convention` | string | No | `scikit_allel` (default) or `selscan` |
| `positions` | integer[] \| null | No | Strictly increasing marker positions; required for `selscan`, validated otherwise |
| `includeEdges` | boolean | No | selscan only: integrate to the chromosome edge when nothing stopped earlier (`--trunc-ok`; default false: null) |
| `keepLowFreq` | boolean | No | selscan only: keep SNPs below `minMaf` in the panel (`--keep-low-freq`; default false) |
| `gapScale` | number \| null | No | selscan only: a step across a wider gap counts `gapScale/gap` (default 20000); null disables |
| `maxGap` | number \| null | No | selscan only: null result when a wider gap is crossed (default 200000); null disables |
| `maxExtend` | integer \| null | No | selscan only: SNPs integrated on each side of the core (`--max-extend-nsl`, default 100); null disables |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `unstandardizedNsl` | number \| null | ln(SL_derived / SL_ancestral) |
| `slAncestral, slDerived` | number \| null | Mean shared length of ancestral / derived pairs |
| `derivedAlleleFrequency` | number | Frequency of the derived core allele |

## Errors

| Code | Message |
|------|---------|
| 1001 | Haplotype lengths differ; core allele not 0/1/missing; core monomorphic; coreIndex or minMaf out of range; unknown convention; selscan convention without positions, with missing alleles or with positions out of order. |

## Examples

### Example 1: Twelve haplotypes, marker 1

```json
{"tool": "nsl_from_haplotypes", "arguments": {"haplotypes": ["111111000001100111", "111110000001110111", "110110100000101010", "111110100000101010", "111111000001110111", "100011000000011010", "111100000001110101", "111100110000111010", "100011000000011010", "111110100000001010", "111111000001110111", "100011100000011010"], "coreIndex": 1, "minMaf": 0}}
```

Response: `{ "unstandardizedNsl": -0.5923424814379799, ... }` scikit-allel `nsl` returns the same value.

### Example 2: selscan convention

Same haplotypes, `"positions": [10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128]`, `"coreIndex": 1`, `"minMaf": 0.1`, `"convention": "selscan"`, `"includeEdges": true`, `"maxExtend": null`. Response `unstandardizedNsl` -0.7600 (selscan `--nsl --maf 0.1 --trunc-ok --max-extend-nsl 0` prints -0.330067 = log10).

## Performance

- **Time Complexity:** O(N·L) per marker for N chromosomes and L markers to the decay point (rehh_scan, xpehh_scan: per marker, whole panel O(N·L²))
- **Space Complexity:** O(N·L)

## References

- Ferrer-Admetlla, A. et al. 2014. On detecting incomplete soft or hard selective sweeps using haplotype structure. *Mol Biol Evol* 31:1275-1291.
- Miles, A. et al. scikit-allel `allel.nsl`.
- Szpiech, Z. A. and Hernandez, R. D. 2014. selscan. *Mol Biol Evol* 31:2824-2827 (selscan 3.2.0 source, `calc_ehh_unidirection` with `--nsl`).

## See Also

- [ihs_from_haplotypes](ihs_from_haplotypes.md), [ehh_decay](ehh_decay.md)
