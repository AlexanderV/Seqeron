# calculate_event_psi

PSI and expression of splicing events in every sample.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `calculate_event_psi` |
| **Method ID** | `TranscriptomeAnalyzer.CalculateEventPSI` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

PSI = expression of the inclusion transcripts / expression of both forms (SUPPA `psiPerEvent`). The two lists of an event, split by condition, are the
input of `test_differential_splicing`.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.SplicingEvents.cs#L150](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingEvents.cs#L150)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `events` | object[] | Yes | `{ eventId, inclusionTranscripts, exclusionTranscripts }`: events of `find_alternative_splicing_events`; other fields are ignored. |
| `samples` | object[] | Yes | Per sample, a map from transcript id to expression (e.g. TPM). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `events` | object[] | `{ eventId, psi, totalExpression }`, one value per sample. The PSI is `"NaN"` when no transcript of the event is expressed; both are `"NaN"` when a transcript is missing from the sample. |

## Errors

| Code | Message |
|------|---------|
| 1001 | events or samples is null |
| 1002 | An expression value is negative or not finite |

## Example

Three samples:

```json
{
  "events": [{"eventId": "e1", "inclusionTranscripts": ["t1", "t3"], "exclusionTranscripts": ["t2"]}],
  "samples": [{"t1": 2, "t3": 4, "t2": 2}, {"t1": 0, "t3": 0, "t2": 0}, {"t1": 2, "t3": 4}]
}
```

**Response:**
```json
{"events": [{"eventId": "e1", "psi": [0.75, "NaN", "NaN"], "totalExpression": [8, 0, "NaN"]}]}
```

The third sample lacks `t2`.

## References

- [TranscriptomeAnalyzer.CalculateEventPSI](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingEvents.cs#L150)
- [Alternative_Splicing.md](../../../algorithms/Transcriptome/Alternative_Splicing.md)
