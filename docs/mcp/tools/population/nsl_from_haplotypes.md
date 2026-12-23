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

As scikit-allel `nsl` (Ferrer-Admetlla et al. 2014): SL is the mean, over pairs of chromosomes carrying a core allele, of the number of consecutive SNPs the pair shares around the core (no EHH cutoff, no gap handling, up to the chromosome ends; the core counts once per direction, so SL = 2 + sum of EHH over the SNPs on each side). Score = `ln(SL_derived / SL_ancestral)`, the opposite sign to `ihs_from_haplotypes`. A missing allele keeps a pair sharing. Null when fewer than two chromosomes carry an allele or the minor allele frequency is not above `minMaf`. Agreement: 60 random data sets with up to 5 % missing alleles vs scikit-allel 1.3.13 (1464 values, max |Δ| 1.9e-15, identical NaN). selscan's `--nsl` integrates an EHH trapezoid and differs from scikit-allel by a constant per-side shift; it is not implemented.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.SelectionScans.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.SelectionScans.cs) (`CalculateNsl`)
- Algorithm doc: [Integrated_Haplotype_Score.md](../../../algorithms/Population_Genetics/Integrated_Haplotype_Score.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `haplotypes` | string[] | Yes | Phased haplotypes, one string per chromosome |
| `coreIndex` | integer | Yes | Focal SNP |
| `minMaf` | number | No | Null unless MAF exceeds this (default 0.05; 0 reproduces scikit-allel) |
| `missingAlleles` | string | No | Missing characters (default ".?") |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `unstandardizedNsl` | number \| null | ln(SL_derived / SL_ancestral) |
| `slAncestral, slDerived` | number \| null | Mean shared length of ancestral / derived pairs |
| `derivedAlleleFrequency` | number | Frequency of the derived core allele |

## Errors

| Code | Message |
|------|---------|
| 1001 | Haplotype lengths differ; core allele not 0/1/missing; core monomorphic; coreIndex or minMaf out of range. |

## Examples

### Example 1: Twelve haplotypes, marker 1

```json
{"tool": "nsl_from_haplotypes", "arguments": {"haplotypes": ["111111000001100111", "111110000001110111", "110110100000101010", "111110100000101010", "111111000001110111", "100011000000011010", "111100000001110101", "111100110000111010", "100011000000011010", "111110100000001010", "111111000001110111", "100011100000011010"], "coreIndex": 1, "minMaf": 0}}
```

Response: `{ "unstandardizedNsl": -0.5923424814379799, ... }` scikit-allel `nsl` returns the same value.

## Performance

- **Time Complexity:** O(N·L) per marker for N chromosomes and L markers to the decay point (rehh_scan, xpehh_scan: per marker, whole panel O(N·L²))
- **Space Complexity:** O(N·L)

## References

- Ferrer-Admetlla, A. et al. 2014. On detecting incomplete soft or hard selective sweeps using haplotype structure. *Mol Biol Evol* 31:1275-1291.
- Miles, A. et al. scikit-allel `allel.nsl`.

## See Also

- [ihs_from_haplotypes](ihs_from_haplotypes.md), [ehh_decay](ehh_decay.md)
