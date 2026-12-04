# nextseq_trim_index

3' stop index of cutadapt --nextseq-trim (qualtrim.nextseq_trim_index) for NextSeq/NovaSeq two-colour chemistry, where a dark cycle is called G with a high quality: the running-sum 3' quality trim in which every upper-case G counts as quality cutoff - 1 (a lower-case g keeps its quality). Bases [0, index) are kept.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `nextseq_trim_index` |
| **Method ID** | `SequenceAssembler.NextSeqTrimIndex` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

3' stop index of cutadapt --nextseq-trim (qualtrim.nextseq_trim_index) for NextSeq/NovaSeq two-colour chemistry, where a dark cycle is called G with a high quality: the running-sum 3' quality trim in which every upper-case G counts as quality cutoff - 1 (a lower-case g keeps its quality). Bases [0, index) are kept.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3573](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3573)
- Algorithm: [Quality Trimming](../../../algorithms/Assembly/Quality_Trimming.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Read bases. |
| `phredScores` | array<integer> | Yes | Decoded Phred scores of the read, one per base (each 0-255). |
| `cutoff` | integer | Yes | 3' cutoff (cutadapt --nextseq-trim). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `index` | integer | 3' stop index: bases [0, index) are kept. |

## Errors

| Code | Message |
|------|---------|
| 4001 | sequence is null, phredScores is null or a score is outside [0, 255] |
| 4002 | sequence and phredScores must have the same length |

## Examples

### Example 1: Dark-cycle G tail removed

**Tool Call:**
```json
{
  "tool": "nextseq_trim_index",
  "arguments": {
    "sequence": "ACGTACGTGGGGGG",
    "phredScores": [
      40,
      40,
      40,
      40,
      40,
      40,
      40,
      40,
      40,
      40,
      40,
      40,
      40,
      40
    ],
    "cutoff": 20
  }
}
```

**Response:**
```json
{
  "index": 8
}
```

## References

- cutadapt `qualtrim.nextseq_trim_index` (v5.2, `--nextseq-trim`). Oracle: `tools/review/oracles/B10/trim_nextseq_polya_oracle.py`.
- [quality_trim_reads](quality_trim_reads.md)
