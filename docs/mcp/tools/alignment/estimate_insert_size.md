# estimate_insert_size

Library insert-size mean/stddev from the template lengths of mapped pairs as BESST 2.2.8 estimates them (libmetrics.get_metrics / getdistr): iterative tail trimming, contig-length bias weights, adjusted mean / sd / skewness / median / mode and the log-normal decision.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `estimate_insert_size` |
| **Method ID** | `SequenceAssembler.EstimateInsertSize` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Library insert-size mean/stddev from the template lengths of mapped pairs as BESST 2.2.8 estimates them (libmetrics.get_metrics / getdistr): iterative tail trimming, contig-length bias weights, adjusted mean / sd / skewness / median / mode and the log-normal decision.

1. **Tail trimming** (`AdjustInsertsizeDist`): repeat { k = 1.5 x `MaxObsDistr`(n, 0.95) (normal quantile of the level at which no normal observation is flagged with probability 0.95, Abramowitz & Stegun 26.2.23 rational approximation as in mathstats); drop every observation with x <= mean - k s or x >= mean + k s; recompute mean and sample sd (n - 1) } until nothing is dropped.
2. **Bias adjustment** (`getdistr`): an insert of size i can only come from a contig not shorter than i, so every observation i is weighted 1 / max(S_i - (i - 1) N_i, 10000) with N_i and S_i the number and total length of the (at most 1000 longest) contigs not shorter than i (the source's one-position table shift and the stale contig length in its inner loop are kept; observations above min(max insert + 1, longest retained contig) are ignored). Without `contigLengths` the weights are 1. Mean, population sd and skewness (`mu_adj`, `sigma_adj`, `skew_adj`), the median (first size where the cumulative weight exceeds half) and the mode (median over the 21 window sizes 1, 6, ..., 101 of the centre of the fullest window) are taken from the weighted histogram.
3. **Log-normal decision**: skewness > 0.5 and ln(median) > ln(mode) selects the log-normal: `logNormalMu` = ln(median), `logNormalSigma` = sqrt(ln(median) - ln(mode)) (BESST then uses `log_normal_param_est.GapEstimator`; implemented as the log-normal mode of `estimate_gap_size`, `SequenceAssembler.EstimateGapSizeLogNormal`, F330).

BESST exits with an error for 1000 or fewer observations; here `minObservations` (default 1000) plays that role. The orientation rules (insert = |tlen| for FR, |tlen| + 2 x read length for RF) belong to the caller. Verified against a literal transcription of the BESST/mathstats source on 220 random samples (normal, log-normal and contaminated; 53 take the log-normal branch).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.BesstEstimators.cs#L115](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.BesstEstimators.cs#L115)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `observedInserts` | array<integer> | Yes | Insert sizes (>= 0) of the uniquely, properly mapped pairs. |
| `contigLengths` | array<integer> | No | Lengths of the assembly's contigs (the maxContigs longest are used) for the bias weights; omit for constant weights. |
| `minObservations` | integer | No | Minimum number of observations (>= 3); BESST requires more than 1000 (default 1000). |
| `maxContigs` | integer | No | Number of longest contigs used for the bias weights (>= 1; BESST uses 1000, default 1000). |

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

### Example 1: Example 1

**Tool Call:**
```json
{
  "tool": "estimate_insert_size",
  "arguments": {
    "observedInserts": [490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 490, 510, 5000, 5000],
    "contigLengths": [100000, 100000, 100000],
    "minObservations": 30
  }
}
```

**Response:**
```json
{
  "mean": 500.001005015025,
  "stdDev": 9.99999994949724,
  "skewness": -0.0002010030060124368,
  "unadjustedMean": 500,
  "unadjustedStdDev": 10.025094142341711,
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

