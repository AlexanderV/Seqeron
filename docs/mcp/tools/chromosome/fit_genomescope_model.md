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

### Example 1: Diploid spectrum (shape only; see the algorithm document for the oracle values)

**Tool Call:**
```json
{
  "tool": "fit_genomescope_model",
  "arguments": {
    "histogram": [
      {"coverage": 1, "frequency": 2000},
      {"coverage": 2, "frequency": 900},
      {"coverage": 3, "frequency": 300},
      {"coverage": 4, "frequency": 120},
      {"coverage": 5, "frequency": 60},
      {"coverage": 6, "frequency": 40},
      {"coverage": 7, "frequency": 30},
      {"coverage": 8, "frequency": 25},
      {"coverage": 9, "frequency": 24},
      {"coverage": 10, "frequency": 26},
      {"coverage": 11, "frequency": 40},
      {"coverage": 12, "frequency": 80},
      {"coverage": 13, "frequency": 150},
      {"coverage": 14, "frequency": 260},
      {"coverage": 15, "frequency": 420},
      {"coverage": 16, "frequency": 600},
      {"coverage": 17, "frequency": 850},
      {"coverage": 18, "frequency": 1100},
      {"coverage": 19, "frequency": 1250},
      {"coverage": 20, "frequency": 1300},
      {"coverage": 21, "frequency": 1200},
      {"coverage": 22, "frequency": 1050},
      {"coverage": 23, "frequency": 880},
      {"coverage": 24, "frequency": 700},
      {"coverage": 25, "frequency": 520},
      {"coverage": 26, "frequency": 400},
      {"coverage": 27, "frequency": 300},
      {"coverage": 28, "frequency": 220},
      {"coverage": 29, "frequency": 170},
      {"coverage": 30, "frequency": 130},
      {"coverage": 31, "frequency": 100},
      {"coverage": 32, "frequency": 80},
      {"coverage": 33, "frequency": 60},
      {"coverage": 34, "frequency": 50},
      {"coverage": 35, "frequency": 40},
      {"coverage": 36, "frequency": 35},
      {"coverage": 37, "frequency": 30},
      {"coverage": 38, "frequency": 25},
      {"coverage": 39, "frequency": 20},
      {"coverage": 40, "frequency": 15},
      {"coverage": 41, "frequency": 10},
      {"coverage": 42, "frequency": 5}
    ],
    "k": 21,
    "ploidy": 2
  }
}
```

**Response:**
```json
{
  "ploidy": 2,
  "k": 21,
  "repetitiveness": 0.026371482289519587,
  "heterozygosities": [1e-05],
  "heterozygosity": 1e-05,
  "kmerCoverage": 9.408316454092285,
  "kmerCoverageStdErr": 1.325461408317741,
  "bias": 0.1820814217401383,
  "modelLength": 16691.995628062814,
  "genomeSize": 13582.256096738765,
  "repeatLength": 0,
  "uniqueLength": 13582.256096738765,
  "repeatFraction": 0,
  "errorRate": 0.0010322791948724763,
  "errorKmers": 5603.672962714846,
  "totalKmers": 261176,
  "deviance": 2539967.561919877,
  "round": 3,
  "topology": 0
}
```

