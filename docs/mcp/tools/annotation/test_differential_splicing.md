# test_differential_splicing

Empirical test of differential splicing between two conditions with replicates.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `test_differential_splicing` |
| **Method ID** | `TranscriptomeAnalyzer.TestDifferentialSplicing` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The empirical method of SUPPA2 `diffSplice` (Trincado et al. 2018, Genome Biol 19:40). The null distribution of an event is the difference in PSI between replicates of one
condition over the `window` differences of the most similar expression, from all events given. Pass all events, not a selection, and at least two replicates in one condition.
p-values are adjusted by Benjamini-Hochberg. Alternatives: `test_differential_splicing_by_rank`, `test_differential_splicing_by_likelihood_ratio`.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.SplicingEvents.cs#L180](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingEvents.cs#L180)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `events` | object[] | Yes | `{ eventId, psi1, expression1, psi2, expression2 }`: PSI (0-1) and total expression in every replicate of condition 1 and 2, e.g. from `calculate_event_psi`. Values missing in a replicate are `"NaN"`. |
| `minimumDeltaPsi` | number | No | Events with a smaller absolute difference get p = 1 (default 0). |
| `window` | integer | No | Number of replicate differences an event is compared with (default 1000). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `results` | object[] | `{ eventId, deltaPsi, meanLog10Expression, pValue, adjustedPValue }`, in input order. `deltaPsi` = condition 2 - condition 1 (means). `"NaN"` for events that cannot be tested. |

## Errors

| Code | Message |
|------|---------|
| 1001 | events is null |
| 1002 | The numbers of PSI and expression values differ, or a condition has no replicate |
| 1003 | A PSI outside 0-1, a negative expression or threshold, or a window below 1 |

## Example

Three events:

```json
{
  "events": [
    {"eventId": "e1", "psi1": [0.1, 0.12, 0.11], "expression1": [20, 22, 21], "psi2": [0.6, 0.62, 0.58], "expression2": [19, 23, 20]},
    {"eventId": "e2", "psi1": [0.5, 0.47, 0.52], "expression1": [30, 28, 33], "psi2": [0.51, 0.49, 0.48], "expression2": [31, 29, 30]},
    {"eventId": "e3", "psi1": [0.8, 0.83, 0.79], "expression1": [10, 12, 11], "psi2": [0.82, 0.78, 0.81], "expression2": [11, 12, 10]}
  ]
}
```

**Response:**
```json
{
  "results": [
    {"eventId": "e1", "deltaPsi": 0.49, "meanLog10Expression": 1.3178639006424184, "pValue": 0, "adjustedPValue": 0},
    {
      "eventId": "e2",
      "deltaPsi": -0.0033333333333332993,
      "meanLog10Expression": 1.4789456953987767,
      "pValue": 0.5,
      "adjustedPValue": 0.5
    },
    {
      "eventId": "e3",
      "deltaPsi": -0.0033333333333332993,
      "meanLog10Expression": 1.04019131040195,
      "pValue": 0.5,
      "adjustedPValue": 0.5
    }
  ]
}
```

Real data need many more events for a usable null distribution.

## References

- [TranscriptomeAnalyzer.TestDifferentialSplicing](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingEvents.cs#L180)
- [Alternative_Splicing.md](../../../algorithms/Transcriptome/Alternative_Splicing.md)
