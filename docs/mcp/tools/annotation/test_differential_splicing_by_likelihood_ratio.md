# test_differential_splicing_by_likelihood_ratio

Test of differential splicing from junction read counts.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `test_differential_splicing_by_likelihood_ratio` |
| **Method ID** | `TranscriptomeAnalyzer.TestDifferentialSplicingByLikelihoodRatio` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The hierarchical model of Shen et al. 2014 (PNAS 111:E5593, the rMATS paper): binomial read counts, a normal distribution of logit PSI between replicates, and a likelihood-ratio
test of |PSI1 - PSI2| <= `threshold`. Paired replicates may correlate. The model is implemented from the paper; the values are not those of the rMATS program. With few
replicates the p-values are too small when the true difference equals the threshold.

This test uses the number of reads, which the tests on PSI values ignore.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.SplicingLikelihoodRatio.cs#L78](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingLikelihoodRatio.cs#L78)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `events` | object[] | Yes | `{ eventId, inclusion1, skipping1, inclusion2, skipping2, inclusionLength, skippingLength }`: reads per replicate of condition 1 and 2 for both forms, and the effective lengths of the forms (default 1). |
| `threshold` | number | No | Largest PSI difference under the null hypothesis (default 0.05; 0 tests for equality). |
| `paired` | boolean | No | Replicate k of both conditions belong together (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `results` | object[] | `{ eventId, psi1, psi2, deltaPsi, standardDeviation1, standardDeviation2, correlation, likelihoodRatio, pValue, adjustedPValue }`, in input order. Standard deviations are those of logit PSI between replicates; `correlation` is `"NaN"` when not paired; all values are `"NaN"` for an event without reads in a condition. |

## Errors

| Code | Message |
|------|---------|
| 1001 | events is null |
| 1002 | The numbers of inclusion and skipping counts differ, or a condition has no replicate |
| 1003 | A negative count, a length that is not positive, or a threshold outside [0, 1) |

## Example

Six replicates per condition:

```json
{
  "events": [
    {
      "eventId": "e1",
      "inclusion1": [15, 17, 28, 17, 17, 25],
      "skipping1": [20, 21, 26, 17, 18, 20],
      "inclusion2": [8, 10, 6, 5, 7, 6],
      "skipping2": [34, 28, 33, 29, 36, 30],
      "inclusionLength": 207,
      "skippingLength": 296
    }
  ]
}
```

**Response:**
```json
{
  "results": [
    {
      "eventId": "e1",
      "psi1": 0.5824266648024548,
      "psi2": 0.24017619120364636,
      "deltaPsi": -0.3422504735988084,
      "standardDeviation1": 0,
      "standardDeviation2": 0,
      "correlation": "NaN",
      "likelihoodRatio": 17.500843683946073,
      "pValue": 2.871802174920469e-05,
      "adjustedPValue": 2.871802174920469e-05
    }
  ]
}
```

## References

- [TranscriptomeAnalyzer.TestDifferentialSplicingByLikelihoodRatio](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingLikelihoodRatio.cs#L78)
- [Alternative_Splicing.md](../../../algorithms/Transcriptome/Alternative_Splicing.md)
