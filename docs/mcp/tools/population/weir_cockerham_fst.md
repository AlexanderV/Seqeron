# weir_cockerham_fst

Weir & Cockerham (1984) F-statistics for any number of populations and multi-allelic loci.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `weir_cockerham_fst` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateWeirCockerham` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Estimates θ (`fst`), F (`fit`) and f (`fis`) of Weir & Cockerham (1984) from diploid genotypes. For each allele of each locus the variance components `a` (between populations), `b` (between individuals within populations) and `c` (between gametes within individuals) are computed with the sample-size corrections n̄ and n_c (eqs. 2–4, r populations); they are summed over the alleles of a locus and over loci, and θ = Σa/Σ(a+b+c), F = 1 − Σc/Σ(a+b+c), f = 1 − Σc/Σ(b+c). A genotype is `[allele1, allele2]`; an allele < 0 is missing and the whole individual is left out of that locus. A population without a genotyped individual at a locus is not counted in r there. A locus with fewer than two populations with data, or mean sample size n̄ ≤ 1, is skipped (`analysed = false`). Values are null when undefined (no polymorphism). The per-locus and per-allele components are returned. Reference implementations: R hierfstat 0.5-11 `wc` and scikit-allel 1.3.13 `weir_cockerham_fst`; 150 random multi-allelic data sets (2–5 populations, 2–6 alleles, up to 25 % missing) agree to < 2e-15. For two populations at biallelic loci from summary counts see `f_statistics`.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs) (`CalculateWeirCockerham`)
- Algorithm doc: [F_Statistics.md](../../../algorithms/Population_Genetics/F_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `loci` | object[] | Yes | Per locus: optional `locusId` and `populations`, each `{populationId, genotypes: [[allele1, allele2], …]}`; negative allele = missing |
| `haploid` | boolean | No | Default false. true: genotypes are `[allele]`; only a, b and theta (hierfstat `wc(diploid=FALSE)`); c, Fit, Fis null |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `fst`, `fit`, `fis` | number \| null | θ, F, f over all analysed loci |
| `a`, `b`, `c` | number \| null | Component sums over alleles and loci |
| `lociAnalysed` | integer | Loci used |
| `loci` | object[] | Per locus: `locusIndex`, `locusId`, `analysed`, `populationsWithData`, `individualsGenotyped`, `meanSampleSize`, `fst`, `fit`, `fis`, `a`, `b`, `c`, `alleles[{allele, a, b, c}]` |

## Errors

| Code | Message |
|------|---------|
| 1001 | A diploid genotype has exactly two alleles: [allele1, allele2]; every locus needs a populations list; every population needs a genotypes list. |

## Examples

### Example 1: One locus, three populations, one missing genotype

**Expected Tool Call:**
```json
{
  "tool": "weir_cockerham_fst",
  "arguments": { "loci": [{"locusId": "L0", "populations": [{"populationId": "P0", "genotypes": [[1, 1], [1, 2], [2, 2], [1, 2], [1, 1], [1, 2]]}, {"populationId": "P1", "genotypes": [[1, 1], [1, 1], [1, 2], [2, 2], [2, 2], [1, 2]]}, {"populationId": "P2", "genotypes": [[1, 2], [2, 2], [2, 2], [1, 2], [1, 1], [-1, -1]]}]}] }
}
```

**Response (abridged):**
```json
{ "fst": -0.08845831769224108, "fit": 0.18500765210360648, "fis": 0.25124156373360496, "lociAnalysed": 1 }
```

hierfstat `wc` gives FST −0.0884583176922411, FIS 0.251241563733605; scikit-allel F 0.18500765210360648.

## Performance

- **Time Complexity:** O(individuals × alleles)
- **Space Complexity:** O(alleles)

## References

- Weir, B. S., and C. C. Cockerham. 1984. Estimating F-statistics for the analysis of population structure. *Evolution* 38:1358–1370.
- Goudet, J. hierfstat (`wc`); Miles, A. et al. scikit-allel (`weir_cockerham_fst`).

## See Also

- [f_statistics](f_statistics.md), [nei_gst](nei_gst.md), [fst](fst.md), [pairwise_fst](pairwise_fst.md)
