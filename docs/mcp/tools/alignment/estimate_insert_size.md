# estimate_insert_size

Library insert-size mean/stddev from the template lengths of mapped pairs as BESST 2.2.8 does (libmetrics.get_metrics/getdistr): (1) tail trimming: repeat { drop observations farther than 1.5*MaxObsDistr(n, 0.95) standard deviations from the mean (normal quantile, Abramowitz & Stegun 26.2.23) and recompute } until none is dropped; (2) contig-length bias adjustment: each insert size i is weighted 1/max(S_i - (i-1)*N_i, 10000) with N_i, S_i = number and total length of the (<= maxContigs longest, BESST 1000) contigs not shorter than i (weights constant without contigLengths); mean, population stddev, skewness, median and the windowed mode of the weighted histogram; (3) log-normal decision: skewness > 0.5 and ln(median) > ln(mode) gives logNormalMu = ln(median), logNormalSigma = sqrt(ln(median) - ln(mode)). Insert = |tlen| for FR libraries, |tlen| + 2*read length for RF (the caller's job).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `estimate_insert_size` |
| **Method ID** | `SequenceAssembler.EstimateInsertSize` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Library insert-size mean/stddev from the template lengths of mapped pairs as BESST 2.2.8 does (libmetrics.get_metrics/getdistr): (1) tail trimming: repeat { drop observations farther than 1.5*MaxObsDistr(n, 0.95) standard deviations from the mean (normal quantile, Abramowitz & Stegun 26.2.23) and recompute } until none is dropped; (2) contig-length bias adjustment: each insert size i is weighted 1/max(S_i - (i-1)*N_i, 10000) with N_i, S_i = number and total length of the (<= maxContigs longest, BESST 1000) contigs not shorter than i (weights constant without contigLengths); mean, population stddev, skewness, median and the windowed mode of the weighted histogram; (3) log-normal decision: skewness > 0.5 and ln(median) > ln(mode) gives logNormalMu = ln(median), logNormalSigma = sqrt(ln(median) - ln(mode)). Insert = |tlen| for FR libraries, |tlen| + 2*read length for RF (the caller's job).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.BesstEstimators.cs#L115](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.BesstEstimators.cs#L115)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `observedInserts` | array<integer> | Yes | Insert sizes (>= 0) of the uniquely, properly mapped pairs. |
| `contigLengths` | array<integer> | No | Lengths of the assembly's contigs (the maxContigs longest are used) for the bias weights; omit for constant weights. |
| `minObservations` | integer | No | Minimum number of observations (>= 3); BESST requires more than 1000 (default 1000). |
| `maxContigs` | integer | No | Number of longest contigs used for the bias weights (>= 1; BESST uses 1000, default 1000). (default: 1000) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `mean` | number | Mean of the bias-adjusted distribution (`mu_adj`). |
| `stdDev` | number | Population standard deviation of the adjusted distribution (`sigma_adj`). |
| `skewness` | number | Skewness of the adjusted distribution (`skew_adj`). |
| `unadjustedMean` | number | Mean after tail trimming, before the bias adjustment. |
| `unadjustedStdDev` | number | Sample standard deviation after tail trimming. |
| `unadjustedSkewness` | number | Skewness after tail trimming. |
| `median` | number | Median of the adjusted distribution. |
| `mode` | number | Windowed mode of the adjusted distribution. |
| `logNormal` | boolean | True when skewness > 0.5 and ln(median) > ln(mode). |
| `logNormalMu` | number | ln(median) when `logNormal`, else 0. |
| `logNormalSigma` | number | sqrt(ln(median) - ln(mode)) when `logNormal`, else 0. |
| `observations` | integer | Number of insert sizes given. |
| `retained` | integer | Number kept by the tail trimming. |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: observedInserts is null, fewer than minObservations observations, a negative insert or contig length, or no observation inside the usable insert range |
| — | ArgumentOutOfRangeException: minObservations < 3 |

## Examples

### Example 1

**Tool Call:**
```json
{
  "tool": "estimate_insert_size",
  "arguments": {
    "observedInserts": "[490, 510, 490, 510, ... x 200, 5000, 5000]",
    "contigLengths": [100000, 100000, 100000],
    "minObservations": 30
  }
}
```

**Response:**
```json
{
  "mean": 500.001005,
  "stdDev": 9.999999949,
  "skewness": -0.000201,
  "unadjustedMean": 500,
  "unadjustedStdDev": 10.025094,
  "unadjustedSkewness": 0,
  "median": 511,
  "mode": 513,
  "logNormal": false,
  "logNormalMu": 0,
  "logNormalSigma": 0,
  "observations": 202,
  "retained": 200
}
```
