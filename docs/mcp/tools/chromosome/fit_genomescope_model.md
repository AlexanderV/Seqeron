# fit_genomescope_model

Fit the GenomeScope 2.0 negative-binomial mixture (ploidy 1-6, topology 0 or any model of -t (1 for ploidy 1-3, 1-2 for 4, 1-5 for 5, 1-16 for 6, -1 = fit all and keep the best), MINPACK lmdif as nlsLM by default, optimizer 'boundedLm' = the former bounded Levenberg-Marquardt) to a k-mer count histogram and report haploid genome size, heterozygosity (sum of the het rates), repeat length and fraction, unique length, per-base sequencing error rate, k-mer coverage, over-dispersion and model amplitude. The last histogram row is dropped as the overflow bin (as genomescope.R) unless dropOverflowBin = false. Fails when no model converges.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `fit_genomescope_model` |
| **Method ID** | `GenomeAssemblyAnalyzer.FitGenomeScopeModel` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Fit the GenomeScope 2.0 negative-binomial mixture (ploidy 1-6, topology 0 or any model of -t (1 for ploidy 1-3, 1-2 for 4, 1-5 for 5, 1-16 for 6, -1 = fit all and keep the best), MINPACK lmdif as nlsLM by default, optimizer 'boundedLm' = the former bounded Levenberg-Marquardt) to a k-mer count histogram and report haploid genome size, heterozygosity (sum of the het rates), repeat length and fraction, unique length, per-base sequencing error rate, k-mer coverage, over-dispersion and model amplitude. The last histogram row is dropped as the overflow bin (as genomescope.R) unless dropOverflowBin = false. Fails when no model converges.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.GenomeScopeFit.cs#L94](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.GenomeScopeFit.cs#L94)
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
| `topology` | integer | No | GenomeScope -t topology: 0 (default), 1..max of the ploidy (ploidy 1-3: 1; 4: 2; 5: 5; 6: 16) or -1 to fit all topologies of the ploidy and keep the best. |
| `optimizer` | string | No | `minpack` (default; MINPACK lmdif as R's nlsLM: clamped bounds, forward-difference Jacobian, factor 0.1, maxiter 200) or `boundedLm` (the library's bounded Levenberg-Marquardt, the default before R10-WP2). |
| `transformExp` | integer | No | GenomeScope `--transform_exp` t (integer in [-10, 10]): the model is fitted to the transformed histogram x^t * y (residuals, valley search, start coverage, error k-mers and model score follow `nls_peak.R` / `score_model.R`); totals stay in the original scale. (default: 1) |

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
| `topology` | integer | Topology of the fitted model. |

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
