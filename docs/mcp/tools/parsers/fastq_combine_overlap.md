# fastq_combine_overlap

Combine two aligned, equally long overlap segments of a read pair (read 2 already reverse-complemented) into consensus bases and qualities with the FLASH rule.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `fastq_combine_overlap` |
| **Method ID** | `QualityScoreAnalyzer.CombineOverlap` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

FLASH `combine_reads.c` (default cap_mismatch_quals off): equal bases keep the higher quality; different bases take the base of higher quality with quality max(2, |q1-q2|); at equal quality read 2's base is taken unless it is N. The tool does not find the overlap.

## Core Documentation Reference

- Source: [QualityScoreAnalyzer.cs#L1058](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/QualityScoreAnalyzer.cs#L1058)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence1` | string | Yes | Overlap of read 1 |
| `quality1` | string | Yes | Qualities of sequence1 |
| `sequence2` | string | Yes | Overlap of read 2 in read-1 orientation |
| `quality2` | string | Yes | Qualities of sequence2 |
| `encoding` | string | No | Quality encoding |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string | Combined bases |
| `quality` | string | Combined quality string |
| `length` | integer | Overlap length |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Strings differ in length |
| 1003 | Quality character outside the encoding range |

## Examples

### Example 1: Mismatch column

**Expected Tool Call:**
```json
{
  "tool": "fastq_combine_overlap",
  "arguments": {
    "sequence1": "AC",
    "quality1": "5I",
    "sequence2": "AG",
    "quality2": "I5"
  }
}
```

**Response:**
```json
{
  "sequence": "AC",
  "quality": "I5",
  "length": 2
}
```

## See Also

- [fastq_statistics](fastq_statistics.md)
