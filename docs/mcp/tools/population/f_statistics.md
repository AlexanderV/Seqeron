# f_statistics

Compute F-statistics (Fis, Fit, Fst) between two populations (Wright or Weir & Cockerham).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `f_statistics` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateFStatistics` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

By default (`estimator = wright`) computes the heterozygosity-based F-statistics from per-variant observed heterozygote counts and allele frequencies (plug-in values, sample-size weighted). With H_I the mean observed heterozygosity, H_S the mean within-population expected heterozygosity, and H_T the total expected heterozygosity (pooled):

- Fis = 1 − H_I/H_S
- Fit = 1 − H_I/H_T
- Fst = 1 − H_S/H_T

`estimator = weir_cockerham` returns the Weir & Cockerham (1984) ANOVA estimators f (`fis`), F (`fit`) and θ (`fst`), combined over loci as ratios of summed variance components; they equal scikit-allel `weir_cockerham_fst` and hierfstat `wc` and may be negative.

For both estimators (1 − Fit) = (1 − Fis)(1 − Fst). A statistic whose denominator is zero (no data, or no variation at that level) is null; a locus with sample size 0 in either population is skipped. Heterozygote counts must be possible for the frequency: since p = c/(2n), some integer allele count c with |c/(2n) − p| ≤ 0.0005 (frequencies rounded to three or more decimals) must satisfy hetObs ≤ min(c, 2n − c) with c − hetObs even; at p = 0 or 1 hetObs must be 0. `estimator` is case-insensitive.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs#L996](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs#L996)
- Algorithm doc: [F_Statistics.md](../../../algorithms/Population_Genetics/F_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `pop1Name` | string | Yes | Population 1 name |
| `pop2Name` | string | Yes | Population 2 name |
| `variantData` | object[] | Yes | Per-variant `{hetObs1, n1, hetObs2, n2, alleleFreq1, alleleFreq2}` |
| `estimator` | string | No | `wright` (default) or `weir_cockerham` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `fst` | number \| null | Fst (Wright: 1 − H_S/H_T; W&C: θ) |
| `fis` | number \| null | Fis (may be negative) |
| `fit` | number \| null | Fit (may be negative) |
| `population1` | string | Echoed population 1 name |
| `population2` | string | Echoed population 2 name |

## Errors

Negative counts, heterozygote counts impossible for the sample size or frequency, frequency outside [0, 1], or unknown estimator.

## Examples

### Example 1: Two-locus hand-calculated F-statistics

**User Prompt:**
> Compute F-statistics for Pop1 vs Pop2 with two loci.

**Expected Tool Call:**
```json
{
  "tool": "f_statistics",
  "arguments": {
    "pop1Name": "Pop1",
    "pop2Name": "Pop2",
    "variantData": [
      { "hetObs1": 20, "n1": 50, "hetObs2": 24, "n2": 50, "alleleFreq1": 0.4, "alleleFreq2": 0.5 },
      { "hetObs1": 30, "n1": 50, "hetObs2": 14, "n2": 50, "alleleFreq1": 0.5, "alleleFreq2": 0.3 }
    ]
  }
}
```

**Response:**
```json
{ "fis": 0.07368, "fit": 0.09744, "fst": 0.02564, "population1": "Pop1", "population2": "Pop2" }
```

H_I = 0.45, H_S = 0.475, H_T = 0.4875 → Fis = 1/19, Fit = 1/13, Fst = 1/39.

### Example 2: Excess heterozygosity → negative Fis

**User Prompt:**
> Single locus, HetObs 60/100 and 60/100 with p = 0.3 and 0.7.

**Expected Tool Call:**
```json
{
  "tool": "f_statistics",
  "arguments": {
    "pop1Name": "Pop1",
    "pop2Name": "Pop2",
    "variantData": [
      { "hetObs1": 60, "n1": 100, "hetObs2": 60, "n2": 100, "alleleFreq1": 0.3, "alleleFreq2": 0.7 }
    ]
  }
}
```

**Response:**
```json
{ "fis": -0.42857, "fit": -0.2, "fst": 0.16, "population1": "Pop1", "population2": "Pop2" }
```

Fis = −3/7, Fit = −1/5, Fst = 4/25.

## Performance

- **Time Complexity:** O(loci)
- **Space Complexity:** O(1)

## References

- Wright, S. (1965). The interpretation of population structure by F-statistics. *Evolution* 19:395–420.
- Weir, B.S. & Cockerham, C.C. (1984). Estimating F-statistics for the analysis of population structure. *Evolution* 38:1358–1370.
- Wikipedia contributors. [F-statistics](https://en.wikipedia.org/wiki/F-statistics).

## See Also

- [fst](fst.md), [pairwise_fst](pairwise_fst.md)
