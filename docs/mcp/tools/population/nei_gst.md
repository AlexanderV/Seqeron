# nei_gst

Nei & Chesser (1983) gene diversities and Gst for any number of populations and alleles.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `nei_gst` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateNeiGst` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Computes, per locus and overall, the gene diversities `hs` (within populations), `ht` (total), `dst = ht − hs`, Nei's `gst = dst/ht`, and from the same Hs, Ht the standardized `gstPrime = D′st/H′t` (hierfstat `Fstp`), Hedrick's (2005) `gstHedrick = s·Dst/((s·Ht − Hs)(1 − Hs))` and Jost's (2008) `dJost = D′st/(1 − Hs)` (s = number of populations). `estimator = neichesser` (default) is Nei & Chesser (1983): H̃s = ñ/(ñ−1)·[1 − Σx̄² − Ho/(2ñ)], H̃t = 1 − Σx̄² + H̃s/(ñ·s) − Ho/(2ñ·s), with ñ the harmonic mean of the sample sizes and the observed heterozygosity `ho` (also `fis = 1 − Ho/Hs`); it equals hierfstat `basic.stats`. `estimator = allelesampling` is the form without the observed-heterozygosity term and with 2ñ sampled gametes (H̃s = 2ñ/(2ñ−1)·mean(1 − Σp²)) used by R mmod `Gst_Nei`, `Gst_Hedrick`, `D_Jost`; `ho` and `fis` are then null. Overall values are the statistics of the means over loci. A negative value (sampling correction) is normal. A genotype is `[allele1, allele2]`; an allele < 0 is missing (individual left out of that locus). A locus with fewer than two populations with data or ñ = 1 is null and left out of the means. 150 random data sets (2–5 populations, 2–6 alleles, up to 25 % missing) agree with hierfstat and mmod to < 2e-15.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs) (`CalculateNeiGst`)
- Algorithm doc: [F_Statistics.md](../../../algorithms/Population_Genetics/F_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `loci` | object[] | Yes | As for `weir_cockerham_fst` |
| `estimator` | string | No | `neichesser` (default) or `allelesampling` |
| `haploid` | boolean | No | Default false. true: genotypes are `[allele]` (hierfstat `basic.stats(diploid=FALSE)`); `ho`, `fis` null; `neichesser` only |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `estimator` | string | Estimator used |
| `populations` | integer | Largest number of populations in a locus |
| `lociAnalysed` | integer | Loci with defined Hs and Ht |
| `overall` | object | `ho`, `hs`, `ht`, `dst`, `dstp`, `htp`, `gst`, `gstPrime`, `gstHedrick`, `dJost`, `fis` (number \| null) |
| `loci` | object[] | `locusIndex`, `locusId`, `statistics` (same members) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Unknown estimator 'x': expected neichesser or allelesampling; a diploid genotype has exactly two alleles (a haploid one exactly one); haploid with allelesampling is rejected. |

## Examples

### Example 1: One locus, three populations

**Expected Tool Call:**
```json
{
  "tool": "nei_gst",
  "arguments": { "loci": [{"locusId": "L0", "populations": [{"populationId": "P0", "genotypes": [[1, 1], [1, 2], [2, 2], [1, 2], [1, 1], [1, 2]]}, {"populationId": "P1", "genotypes": [[1, 1], [1, 1], [1, 2], [2, 2], [2, 2], [1, 2]]}, {"populationId": "P2", "genotypes": [[1, 2], [2, 2], [2, 2], [1, 2], [1, 1], [-1, -1]]}]}] }
}
```

**Response (abridged):**
```json
{ "overall": { "ho": 0.411111, "hs": 0.549925, "ht": 0.520345, "dst": -0.029580, "gst": -0.056846, "fis": 0.252423 } }
```

hierfstat `basic.stats` gives Ho 0.411111111111111, Hs 0.549924924924925, Ht 0.520345345345345, Dst −0.029579579579579, Fst −0.056846053960467, Fis 0.252423208191126.

## Performance

- **Time Complexity:** O(individuals × alleles)
- **Space Complexity:** O(alleles)

## References

- Nei, M. and Chesser, R. K. 1983. Estimation of fixation indices and gene diversities. *Annals of Human Genetics* 47:253–259.
- Nei, M. 1973. Analysis of gene diversity in subdivided populations. *PNAS* 70:3321–3323.
- Hedrick, P. W. 2005. A standardized genetic differentiation measure. *Evolution* 59:1633–1638. Jost, L. 2008. GST and its relatives do not measure differentiation. *Molecular Ecology* 17:4015–4026.
- Goudet, J. hierfstat (`basic.stats`); Winter, D. mmod.

## See Also

- [weir_cockerham_fst](weir_cockerham_fst.md), [f_statistics](f_statistics.md)
