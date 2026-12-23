# test_isoform_switching

Find isoform switches between two conditions with replicates and test them.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `test_isoform_switching` |
| **Method ID** | `TranscriptomeAnalyzer.TestIsoformSwitching` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Differential transcript usage of SUPPA2: the fraction of the gene expression that an isoform makes up takes the place of the PSI in `test_differential_splicing`. A switch is a gene in which one
isoform loses and another gains more than `switchThreshold`; it is reported whatever its p-values. All isoforms given make up the null distribution, so pass the whole transcriptome.
At least two replicates in one condition are needed for p-values. Without replicates: `detect_isoform_switching`.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.cs#L1181](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs#L1181)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `isoforms` | object[] | Yes | `{ transcriptId, geneId, expression1, expression2 }`: expression (e.g. TPM) in every replicate of condition 1 and 2. |
| `switchThreshold` | number | No | Smallest change of the isoform fraction, exclusive (default 0.3). |
| `window` | integer | No | Number of replicate differences an isoform is compared with (default 1000). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `switches` | object[] | `{ geneId, decreasedTranscript, increasedTranscript, decreasedUsageChange, increasedUsageChange, switchScore, decreasedPValue, increasedPValue, decreasedAdjustedPValue, increasedAdjustedPValue }`. `switchScore` is the sum of the two changes; p-values are `"NaN"` without replicates. |

## Errors

| Code | Message |
|------|---------|
| 1001 | isoforms is null |
| 1002 | A condition has no replicate, or the isoforms of a gene differ in their number |
| 1003 | A negative expression or threshold, or a window below 1 |

## Example

Five genes:

```json
{
  "isoforms": [
    {"transcriptId": "A0", "geneId": "A", "expression1": [60, 50, 70], "expression2": [20, 15, 25]},
    {"transcriptId": "A1", "geneId": "A", "expression1": [30, 40, 20], "expression2": [25, 30, 20]},
    {"transcriptId": "A2", "geneId": "A", "expression1": [10, 10, 10], "expression2": [55, 55, 55]},
    {"transcriptId": "B0", "geneId": "B", "expression1": [8, 9, 10], "expression2": [9, 8, 10]},
    {"transcriptId": "B1", "geneId": "B", "expression1": [2, 1, 2], "expression2": [2, 2, 1]},
    {"transcriptId": "C0", "geneId": "C", "expression1": [100, 110, 90], "expression2": [120, 95, 105]},
    {"transcriptId": "D0", "geneId": "D", "expression1": [5, 6, 4], "expression2": [1, 2, 1]},
    {"transcriptId": "D1", "geneId": "D", "expression1": [1, 2, 1], "expression2": [6, 5, 7]},
    {"transcriptId": "F0", "geneId": "F", "expression1": [40, 42, 38], "expression2": [41, 39, 44]},
    {"transcriptId": "F1", "geneId": "F", "expression1": [40, 36, 43], "expression2": [38, 42, 41]}
  ]
}
```

**Response:**
```json
{
  "switches": [
    {
      "geneId": "A",
      "decreasedTranscript": "A0",
      "increasedTranscript": "A2",
      "decreasedUsageChange": -0.4,
      "increasedUsageChange": 0.45,
      "switchScore": 0.8500000000000001,
      "decreasedPValue": 0,
      "increasedPValue": 0,
      "decreasedAdjustedPValue": 0,
      "increasedAdjustedPValue": 0
    },
    {
      "geneId": "D",
      "decreasedTranscript": "D0",
      "increasedTranscript": "D1",
      "decreasedUsageChange": -0.6099206349206351,
      "increasedUsageChange": 0.6099206349206348,
      "switchScore": 1.21984126984127,
      "decreasedPValue": 0,
      "increasedPValue": 0,
      "decreasedAdjustedPValue": 0,
      "increasedAdjustedPValue": 0
    }
  ]
}
```

## References

- [TranscriptomeAnalyzer.TestIsoformSwitching](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs#L1181)
- [Alternative_Splicing.md](../../../algorithms/Transcriptome/Alternative_Splicing.md)
