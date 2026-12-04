# fit_genomescope_model

Fit the GenomeScope 2.0 negative-binomial mixture (ploidy 1-6, topology 0, bounded Levenberg-Marquardt in place of nlsLM) to a k-mer count histogram and report haploid genome size, heterozygosity (sum of the het rates), repeat length and fraction, unique length, per-base sequencing error rate, k-mer coverage, over-dispersion and model amplitude. The last histogram row is dropped as the overflow bin (as genomescope.R) unless dropOverflowBin = false. Fails when no model converges.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `fit_genomescope_model` |
| **Method ID** | `GenomeAssemblyAnalyzer.FitGenomeScopeModel` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Fit the GenomeScope 2.0 negative-binomial mixture (ploidy 1-6, topology 0, bounded Levenberg-Marquardt in place of nlsLM) to a k-mer count histogram and report haploid genome size, heterozygosity (sum of the het rates), repeat length and fraction, unique length, per-base sequencing error rate, k-mer coverage, over-dispersion and model amplitude. The last histogram row is dropped as the overflow bin (as genomescope.R) unless dropOverflowBin = false. Fails when no model converges.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.GenomeScopeFit.cs#L80](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.GenomeScopeFit.cs#L80)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `histogram` | array<object> | Yes | k-mer histogram (coverage, frequency), ascending coverage from 1 (jellyfish histo / kmc_tools histogram). |
| `k` | integer | Yes | k-mer length (>= 1). |
| `ploidy` | integer | No | Ploidy 1-6 (default 2). |
| `maxKmerCoverage` | integer | No | Ignore k-mers above this coverage; -1 = no limit (GenomeScope --max_kmercov). |
| `initialKmerCoverage` | number | No | Initial k-mer coverage; -1 = detect (GenomeScope --kmercov). |
| `dropOverflowBin` | boolean | No | Drop the last histogram row (overflow bin), as genomescope.R (default true). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ploidy` | integer | |
| `k` | integer | |
| `repetitiveness` | number | |
| `heterozygosities` | array<number> | |
| `heterozygosity` | number | |
| `kmerCoverage` | number | |
| `kmerCoverageStdErr` | number | |
| `bias` | number | |
| `modelLength` | number | |
| `genomeSize` | number | |
| `repeatLength` | number | |
| `uniqueLength` | number | |
| `repeatFraction` | number | |
| `errorRate` | number | |
| `errorKmers` | number | |
| `totalKmers` | number | |
| `deviance` | number | |
| `round` | integer | |

## Errors

| Code | Message |
|------|---------|
| 1001 | Histogram cannot be null |
| 1002 | k must be at least 1 |
| 1003 | Ploidy must be between 1 and 6 |

## Examples

### Example 1: Diploid spectrum

**Tool Call:**
```json
{
  "histogram": [
    {
      "coverage": 1,
      "frequency": 2000
    },
    {
      "coverage": 2,
      "frequency": 900
    },
    "..."
  ],
  "k": 21,
  "ploidy": 2
}
```

The histogram is abbreviated here; the numerical reference (simulated diploid spectrum, genome size, heterozygosity, repeat fraction, error rate compared with the Python oracle) is in the algorithm document.
