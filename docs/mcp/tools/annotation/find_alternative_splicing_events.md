# find_alternative_splicing_events

Find local alternative-splicing events of annotated isoforms.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_alternative_splicing_events` |
| **Method ID** | `TranscriptomeAnalyzer.FindAlternativeSplicingEvents` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Event definitions and names of SUPPA (Alamancos et al. 2015, RNA 21:1521): skipped exon (SE), retained intron (RI), alternative 5' and 3' splice site (A5, A3), mutually
exclusive exons (MX), alternative first and last exon (AF, AL). Isoforms are compared within a gene, sequence and strand. `inclusionLevel` is the PSI from the `expression` of
the isoforms given; for several samples pass the events to `calculate_event_psi`. See [Alternative_Splicing.md](../../../algorithms/Transcriptome/Alternative_Splicing.md).

This tool compares transcripts. `detect_alternative_splicing` predicts splice sites in a sequence.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.SplicingEvents.cs#L101](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingEvents.cs#L101)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `isoforms` | object[] | Yes | `{ transcriptId, geneId, exons: [{ start, end }], strand, sequenceName, expression }`. Exons are inclusive, on the forward axis for both strands. `strand` is `+` (default) or `-`; `sequenceName` (default empty) is used in the event names; `expression` (default 0) e.g. in TPM. |
| `boundary` | string | No | `Strict` (default): the two forms share all flanking splice sites. `Variable`: the sites around the variable part may differ. |
| `boundaryTolerance` | integer | No | Largest distance in bases of flanking sites that count as the same, for `Variable` (default 10). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `events` | object[] | `{ eventId, geneId, eventType, strand, start, end, inclusionTranscripts, exclusionTranscripts, inclusionLevel }`. `eventId` is the SUPPA name; `eventType` is `SkippedExon`, `RetainedIntron`, `AlternativeFivePrimeSS`, `AlternativeThreePrimeSS`, `MutuallyExclusiveExons`, `AlternativeFirstExon` or `AlternativeLastExon`; `inclusionLevel` is `"NaN"` when no isoform is expressed. |

## Errors

| Code | Message |
|------|---------|
| 1001 | isoforms is null |
| 1002 | Unknown boundary or strand, or an exon ends before it starts |
| 1003 | A negative tolerance or expression |

## Example

Skipped exon:

```json
{
  "isoforms": [
    {
      "transcriptId": "t1",
      "geneId": "G",
      "exons": [{"start": 100, "end": 200}, {"start": 300, "end": 400}, {"start": 500, "end": 600}],
      "strand": "+",
      "sequenceName": "c",
      "expression": 30
    },
    {
      "transcriptId": "t2",
      "geneId": "G",
      "exons": [{"start": 100, "end": 200}, {"start": 500, "end": 600}],
      "strand": "+",
      "sequenceName": "c",
      "expression": 10
    }
  ]
}
```

**Response:**
```json
{
  "events": [
    {
      "eventId": "G;SE:c:200-300:400-500:+",
      "geneId": "G",
      "eventType": "SkippedExon",
      "strand": "+",
      "start": 300,
      "end": 400,
      "inclusionTranscripts": ["t1"],
      "exclusionTranscripts": ["t2"],
      "inclusionLevel": 0.75
    }
  ]
}
```

## References

- [TranscriptomeAnalyzer.FindAlternativeSplicingEvents](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingEvents.cs#L101)
- [Alternative_Splicing.md](../../../algorithms/Transcriptome/Alternative_Splicing.md)
