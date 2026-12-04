# quality_trim_index

The cut interval of the BWA/cutadapt running-sum quality trim (cutadapt qualtrim.quality_trim_index) of one read from its decoded Phred scores: subtract the cutoff from each score and cut each end at the minimum partial sum. Returns the half-open interval [start, stop) of the bases to keep ((0, 0) when nothing survives). A cutoff < 1 leaves that end untrimmed. bwaMinLength = 35 reproduces BWA's BWA_MIN_RDLEN floor of the 3' scan, 0 = cutadapt's unrestricted scan. quality_trim_reads applies this per read (and returns the trimmed sequences).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `quality_trim_index` |
| **Method ID** | `SequenceAssembler.QualityTrimIndex` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The cut interval of the BWA/cutadapt running-sum quality trim (cutadapt qualtrim.quality_trim_index) of one read from its decoded Phred scores: subtract the cutoff from each score and cut each end at the minimum partial sum. Returns the half-open interval [start, stop) of the bases to keep ((0, 0) when nothing survives). A cutoff < 1 leaves that end untrimmed. bwaMinLength = 35 reproduces BWA's BWA_MIN_RDLEN floor of the 3' scan, 0 = cutadapt's unrestricted scan. quality_trim_reads applies this per read (and returns the trimmed sequences).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3464](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L3464)
- Algorithm: [Quality Trimming](../../../algorithms/Assembly/Quality_Trimming.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `phredScores` | array<integer> | Yes | Decoded Phred scores of the read, one per base (each 0-255). |
| `cutoffFront` | integer | No | 5' cutoff (cutadapt -q 5',...); < 1 leaves the 5' end untrimmed. Default 0. (default: 0) |
| `cutoffBack` | integer | No | 3' cutoff (cutadapt -q ...,3'; BWA aln -q); < 1 leaves the 3' end untrimmed. Default 20. (default: 20) |
| `bwaMinLength` | integer | No | BWA BWA_MIN_RDLEN floor of the 3' scan (>= 0; default 0 = cutadapt, 35 = BWA). (default: 0) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `start` | integer | First kept base (0-based). |
| `stop` | integer | One past the last kept base: bases [start, stop) are kept; (0, 0) when nothing survives. |

## Errors

| Code | Message |
|------|---------|
| 4001 | phredScores is null or a score is outside [0, 255] |
| 4002 | bwaMinLength cannot be negative |

## Examples

### Example 1: cutadapt worked example (Phred 42,40,26,27,8,7,11,4,2,3, 3' cutoff 10)

**Tool Call:**
```json
{
  "tool": "quality_trim_index",
  "arguments": {
    "phredScores": [
      42,
      40,
      26,
      27,
      8,
      7,
      11,
      4,
      2,
      3
    ],
    "cutoffFront": 0,
    "cutoffBack": 10
  }
}
```

**Response:**
```json
{
  "start": 0,
  "stop": 4
}
```

### Example 2: Reversed read, 5' cutoff only (cutadapt -q 10,0)

**Tool Call:**
```json
{
  "tool": "quality_trim_index",
  "arguments": {
    "phredScores": [
      3,
      2,
      4,
      11,
      7,
      8,
      27,
      26,
      40,
      42
    ],
    "cutoffFront": 10,
    "cutoffBack": 0
  }
}
```

**Response:**
```json
{
  "start": 6,
  "stop": 10
}
```

## References

- cutadapt `qualtrim.quality_trim_index` (v5.2); BWA `bwa_trim_read` (`BWA_MIN_RDLEN` = 35). Oracle: `tools/review/oracles/B10/trim_cutadapt_oracle.py`.
- [quality_trim_reads](quality_trim_reads.md)
