# gap_observation_std_dev

Standard deviation of the observed distance o = o1 + o2 of a spanning mate pair given the gap d between two contigs (BESST stddev_given_d, param_est.py; GapEst model): under the model o has density N(o + d; mean, sd^2) * w(o) / G(d) with the weight w of the contig-end truncation; the result is sqrt(E[X^2] - E[X]^2) of X = o + d with the three linear pieces of w integrated as BESST does (normal mass beyond 5 sd dropped; closed-form centred moments). 0 when the variance is negative or not a number (as BESST).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `gap_observation_std_dev` |
| **Method ID** | `SequenceAssembler.GapObservationStdDev` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Standard deviation of the observed distance o = o1 + o2 of a spanning mate pair given the gap d between two contigs (BESST stddev_given_d, param_est.py; GapEst model): under the model o has density N(o + d; mean, sd^2) * w(o) / G(d) with the weight w of the contig-end truncation; the result is sqrt(E[X^2] - E[X]^2) of X = o + d with the three linear pieces of w integrated as BESST does (normal mass beyond 5 sd dropped; closed-form centred moments). 0 when the variance is negative or not a number (as BESST).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.BesstEstimators.cs#L26](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.BesstEstimators.cs#L26)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `insertMean` | number | Yes | Library mean outer insert size (> 0). |
| `insertStdDev` | number | Yes | Library insert size standard deviation (> 0). |
| `readLength` | integer | Yes | Read length (>= 1). |
| `contig1Length` | integer | Yes | Length of the first contig (>= readLength). |
| `contig2Length` | integer | Yes | Length of the second contig (>= readLength). |
| `gap` | number | Yes | Gap size d between the contigs (negative = overlap). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `stdDev` | number | see the tool description |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- BESST `stddev_given_d` (`param_est.py`); oracle `tools/review/oracles/B10/besst_estimators_oracle.py`.
