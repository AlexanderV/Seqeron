# fastq_position_quality

Per-position Phred quality distribution of the reads (mean, median, quartiles, 10th/90th percentile), as FastQC 'Per base sequence quality' with --nogroup.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `fastq_position_quality` |
| **Method ID** | `QualityScoreAnalyzer.CalculatePerPositionQualityDistribution` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Percentile P is the lowest score whose cumulative count reaches floor(N*P/100) (rank at least 1), N reads covering the position. Solexa+64 input is converted to Phred first.

## Core Documentation Reference

- Source: [QualityScoreAnalyzer.cs#L575](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/QualityScoreAnalyzer.cs#L575)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `content` | string | Yes | FASTQ content |
| `encoding` | string | No | Quality encoding |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `positions` | array | position, count, mean, median, lowerQuartile, upperQuartile, percentile10, percentile90 |
| `readCount` | integer | Number of reads |

## Errors

| Code | Message |
|------|---------|
| 1001 | Content cannot be null or empty |
| 1002 | Invalid encoding |
| 1003 | Malformed FASTQ |

## Examples

### Example 1: Two reads

**Expected Tool Call:**
```json
{
  "tool": "fastq_position_quality",
  "arguments": {
    "content": "@a\nAC\n+\nII\n@b\nA\n+\n5\n",
    "encoding": "phred33"
  }
}
```

**Response:**
```json
{
  "positions": [
    {
      "position": 1,
      "count": 2,
      "mean": 30,
      "median": 20,
      "lowerQuartile": 20,
      "upperQuartile": 20,
      "percentile10": 20,
      "percentile90": 20
    },
    {
      "position": 2,
      "count": 1,
      "mean": 40,
      "median": 40,
      "lowerQuartile": 40,
      "upperQuartile": 40,
      "percentile10": 40,
      "percentile90": 40
    }
  ],
  "readCount": 2
}
```

## See Also

- [fastq_statistics](fastq_statistics.md)
