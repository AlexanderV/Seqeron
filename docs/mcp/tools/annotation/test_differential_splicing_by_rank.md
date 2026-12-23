# test_differential_splicing_by_rank

Rank test of differential splicing between two conditions.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `test_differential_splicing_by_rank` |
| **Method ID** | `TranscriptomeAnalyzer.TestDifferentialSplicingByRank` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The classical method of SUPPA2 `diffSplice`: every event on its own by the Mann-Whitney U test, or by the Wilcoxon signed-rank test for paired replicates. p-values are
adjusted by Benjamini-Hochberg over the tested events. It needs many replicates: with 3 against 3 the smallest possible p-value is 0.1.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.SplicingRankTest.cs#L35](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingRankTest.cs#L35)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `events` | object[] | Yes | `{ eventId, psi1, psi2 }`: PSI (0-1) in every replicate of condition 1 and 2. Values missing in a replicate are `"NaN"`. |
| `paired` | boolean | No | Replicate k of both conditions belong together (default false). |
| `useMedian` | boolean | No | `deltaPsi` from medians instead of means (default false). |
| `maximumMissingFraction` | number | No | Events with a larger fraction of missing values in a condition are not tested (default 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `results` | object[] | `{ eventId, deltaPsi, pValue, adjustedPValue }`, in input order; `"NaN"` for events that are not tested. |

## Errors

| Code | Message |
|------|---------|
| 1001 | events is null |
| 1002 | A condition has no replicate, or paired conditions differ in their number |
| 1003 | A PSI or maximumMissingFraction outside 0-1 |

## Example

Six against six replicates:

```json
{
  "events": [
    {"eventId": "up", "psi1": [0.1, 0.15, 0.2, 0.12, 0.18, 0.11], "psi2": [0.5, 0.45, 0.62, 0.4, 0.55, 0.58]},
    {"eventId": "missing", "psi1": [0.1, "NaN", 0.3, 0.2, 0.25, 0.35], "psi2": [0.4, 0.6, 0.5, 0.45, 0.7, 0.3]}
  ]
}
```

**Response:**
```json
{
  "results": [
    {"eventId": "up", "deltaPsi": 0.3733333333333333, "pValue": 0.0021645021645021645, "adjustedPValue": 0.0021645021645021645},
    {"eventId": "missing", "deltaPsi": "NaN", "pValue": "NaN", "adjustedPValue": "NaN"}
  ]
}
```

Complete separation: p = 2/924.

## References

- [TranscriptomeAnalyzer.TestDifferentialSplicingByRank](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingRankTest.cs#L35)
- [Alternative_Splicing.md](../../../algorithms/Transcriptome/Alternative_Splicing.md)
