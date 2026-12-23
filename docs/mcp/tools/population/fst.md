# fst

Compute Fst between two populations (Wright or Hudson estimator).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `fst` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateFst` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

By default (`estimator = wright`) computes Wright's fixation index `Fst = σ²_S / (p̄(1−p̄))`, as a ratio of sums over loci, where `σ²_S` is the sample-size-weighted variance of allele frequencies between the two populations and `p̄(1−p̄)` is the expected heterozygosity of the pooled allele frequency. Fst is 0 for identical populations (panmixia) and 1 for fixed differences (complete differentiation). This is the plug-in value: the frequencies are treated as the population frequencies. `estimator = hudson` corrects for sampling (Bhatia et al. 2013, eq. 10; ratio of sums over loci; equals scikit-allel `hudson_fst`; may be slightly negative): per locus `num = (p1−p2)² − p1(1−p1)/(2n1−1) − p2(1−p2)/(2n2−1)`, `den = p1(1−p2) + p2(1−p1)`, where `n` is the number of diploid individuals. `fst` is null when undefined (empty input, or every locus fixed for the same allele); a locus with sample size 0 in either population is skipped. The two populations must have the same per-locus count. The Weir & Cockerham estimator needs heterozygote counts: see `f_statistics`.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs#L893](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs#L893)
- Algorithm doc: [F_Statistics.md](../../../algorithms/Population_Genetics/F_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `population1` | object[] | Yes | Per-variant `{alleleFreq, sampleSize}` for population 1 |
| `population2` | object[] | Yes | Per-variant `{alleleFreq, sampleSize}` for population 2 (same locus count) |
| `estimator` | string | No | `wright` (default) or `hudson`. `sampleSize` = diploid individuals |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `fst` | number \| null | Fst; Wright in [0, 1], Hudson may be slightly negative; null when undefined |

## Errors

| Code | Message |
|------|---------|
| 1001 | The two populations' per-locus allele frequency counts must match; negative sample size, frequency outside [0, 1], or unknown estimator. |

## Examples

### Example 1: Single locus p1 = 0.8, p2 = 0.2

**User Prompt:**
> Fst between two populations with alt-allele frequency 0.8 and 0.2 (100 samples each)?

**Expected Tool Call:**
```json
{
  "tool": "fst",
  "arguments": {
    "population1": [{ "alleleFreq": 0.8, "sampleSize": 100 }],
    "population2": [{ "alleleFreq": 0.2, "sampleSize": 100 }]
  }
}
```

**Response:**
```json
{ "fst": 0.36 }
```

p̄ = 0.5, variance = 0.09, het = 0.25 → Fst = 0.09/0.25 = 0.36.

### Example 2: Fixed differences

**User Prompt:**
> Fst when one population is fixed for the allele and the other lacks it entirely?

**Expected Tool Call:**
```json
{
  "tool": "fst",
  "arguments": {
    "population1": [{ "alleleFreq": 1.0, "sampleSize": 100 }],
    "population2": [{ "alleleFreq": 0.0, "sampleSize": 100 }]
  }
}
```

**Response:**
```json
{ "fst": 1.0 }
```

Complete differentiation.

## Performance

- **Time Complexity:** O(loci)
- **Space Complexity:** O(1)

## References

- Wright, S. (1965). The interpretation of population structure by F-statistics. *Evolution* 19:395–420.
- Bhatia, G. et al. (2013). Estimating and interpreting FST: the impact of rare variants. *Genome Research* 23:1514–1521.
- Wikipedia contributors. [Fixation index](https://en.wikipedia.org/wiki/Fixation_index).

## See Also

- [pairwise_fst](pairwise_fst.md), [f_statistics](f_statistics.md)
