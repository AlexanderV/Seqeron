# estimate_gap_size

Maximum-likelihood gap size between two contigs from the mate pairs that span it (GapEst, Sahlin, Street, Lundeberg & Arvestad 2012): corrects the naive estimate mean insert - mean(o) for the truncation of the observed distances by the contig ends. Each observation o = distance from the outer end of read 1 to the end of contig 1 facing the gap + the same for read 2 (reads included). Root of mean insert - mean(o) = d + sigma^2 G'(d)/G(d) found by bisection in GapEst's bracket; negative = overlap. When a contig is not longer than 2 sigma (as BESST) the naive gap is returned (usedMaximumLikelihood false). The estimate depends on the observations only through their mean; stdDevGivenGap is BESST's stddev_given_d at the estimate (the standard deviation of the observed distances expected under the model, closed-form truncated-normal moments; absent when the naive gap is returned). Log-normal libraries (estimate_insert_size reports logNormal = true): give logNormalMu and logNormalSigma to use BESST's log-normal gap estimator (mathstats log_normal_param_est.GapEstimator: crossing of n*g'(d)/g(d) and the log-normal observation term, Newton-Raphson with linear-search fallback or method 'linear'); insertMean/insertStdDev are then ignored (pass any positive numbers), naiveGap = exp(mu + sigma^2/2) - mean(o) and stdDevGivenGap is absent (BESST defines none for the log-normal case); the source's numerics are kept, including its raises (division by zero, log of a non-positive number) which are errors here.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `estimate_gap_size` |
| **Method ID** | `SequenceAssembler.EstimateGapSize` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Maximum-likelihood gap size between two contigs from the mate pairs that span it (GapEst, Sahlin, Street, Lundeberg & Arvestad 2012, Bioinformatics 28:2215), corrected for the truncation of the observed distances by the contig ends.

Model: a spanning pair has outer insert X = o1 + o2 + d ~ N(mu, sigma^2); the observed sum o has density N(o + d) w(o) / G(d) with the weight w(o) = number of (o1, o2) positions with that sum (piecewise linear: 0 at 2r-1, slope 1 up to cmin+r, plateau to cmax+r, falling to 0 at cmin+cmax+1) and G(d) the integral of w(o) N(o + d). d log L / d d = 0 gives `mu - mean(o) = d + sigma^2 G'(d) / G(d)`; G and G' are closed-form normal CDF/PDF integrals. The root is bisected in GapEst's bracket `[floor(-c1-c2) + floor(max(mu-2 sigma, 2r)), floor(mu + 2 sigma - 2r)]` (outside it the bracket end is returned) to 1e-9 bp. Verified against the literal transcription of the authors' implementation (BESST `param_est.py`, 3000/3000 within its 0.1 bp bisection) and scipy `quad` + `brentq` (within 1e-3). The estimate depends on the observations only through their mean. `stdDevGivenGap` is BESST's `stddev_given_d` (mathstats `param_est.py`; Sahlin et al. 2014 supplement) at the estimate: the standard deviation of the observed distances under the model, from closed-form truncated-normal moments of the three linear pieces of w(o) (limits clamped at mu + 5 sigma as in BESST); checked against the literal BESST transcription and scipy `quad` on 240 random cases (relative 6e-8). BESST's log-normal gap estimator (`log_normal_param_est.GapEstimator`) is the log-normal mode below (F330); the log-normal library parameters come from `estimate_insert_size`.

**Log-normal libraries (R2-WP8).** With `logNormalMu` and `logNormalSigma` the result is BESST 2.2.8's `mathstats.log_normal_param_est.GapEstimator` (`SequenceAssembler.EstimateGapSizeLogNormal`): the crossing of `n*g'(d)/g(d)` and the log-normal observation term, with all numerical quirks of the source kept (see Scaffolding.md 5.5.2); `naiveGap` = exp(mu + sigma^2/2) - mean(o), `stdDevGivenGap` is absent (BESST defines none for the log-normal case). Situations in which the Python source raises (division by zero, log of a non-positive number) are errors.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L2349](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L2349)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `insertMean` | number | Yes | Library mean outer insert size (> 0). |
| `insertStdDev` | number | Yes | Library insert size standard deviation (> 0). |
| `readLength` | integer | Yes | Read length (>= 1). |
| `contig1Length` | integer | Yes | Length of the first contig (>= readLength). |
| `contig2Length` | integer | Yes | Length of the second contig (>= readLength). |
| `observedDistances` | array<number> | Yes | Observed distances o = o1 + o2 of the spanning pairs (at least one). |
| `logNormalMu` | number | No | Log-normal library mu = ln(median) (estimate_insert_size.logNormalMu); with logNormalSigma selects the BESST log-normal estimator. |
| `logNormalSigma` | number | No | Log-normal library sigma > 0 (estimate_insert_size.logNormalSigma). |
| `logNormalMethod` | string | No | Log-normal root finder: 'NR' (default, Newton-Raphson with linear fallback) or 'linear'. |
| `logNormalStepSize` | number | No | Log-normal linear-search step in bp; 0 = BESST default min(sd/10, 300). (default: 0) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `gap` | number | Gap size estimate d (negative = overlap): the ML value, or `naiveGap` when `usedMaximumLikelihood` is false. |
| `naiveGap` | number | insertMean - mean(o): ignores the truncation (biased towards short gaps). |
| `observations` | integer | Number of spanning pairs. |
| `usedMaximumLikelihood` | boolean | False when a contig is not longer than 2 sigma (BESST rule): the naive gap is returned. |
| `stdDevGivenGap` | number | BESST `stddev_given_d` at the estimated gap; absent when the naive gap is returned. |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: observedDistances is null |
| — | ArgumentOutOfRangeException: insertMean or insertStdDev not positive, readLength < 1, a contig shorter than readLength, no / non-finite observation |

## Examples

### Example 1

**Tool Call:**
```json
{
  "tool": "estimate_gap_size",
  "arguments": {
    "insertMean": 200,
    "insertStdDev": 30,
    "readLength": 100,
    "contig1Length": 1917,
    "contig2Length": 3688,
    "observedDistances": [
      279.89,
      289.89
    ]
  }
}
```

**Response:**
```json
{
  "gap": -72.789,
  "naiveGap": -84.89,
  "observations": 2,
  "usedMaximumLikelihood": true,
  "stdDevGivenGap": 27.5796
}
```
