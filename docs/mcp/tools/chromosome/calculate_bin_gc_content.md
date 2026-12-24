# calculate_bin_gc_content

GC fraction of consecutive bins of a chromosome.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `calculate_bin_gc_content` |
| **Method ID** | `ChromosomeAnalyzer.CalculateBinGcContent` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

GC bases divided by all A, C, G, T and U bases of every bin. The list is the value of this chromosome in the `binGcContent` input of
`detect_aneuploidy`, which corrects the depth for GC bias; use the same `binSize` there. The last bin may be shorter.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.cs#L802](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L802)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Sequence (not empty). |
| `binSize` | integer | No | Bin size in bp (default 1,000,000). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `gcContent` | (number \| "NaN")[] | GC fraction (0-1) of every bin; `"NaN"` for a bin without bases. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | binSize must be positive |

## Example

Bins of 4 bp:

```json
{"sequence": "GCATggccNNNNNGNNAC", "binSize": 4}
```

**Response:**
```json
{"gcContent": [0.5, 1, "NaN", 1, 0.5]}
```

The third bin holds only N; the last one is 2 bp long.

## References

- [ChromosomeAnalyzer.CalculateBinGcContent](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L802)
- [Aneuploidy_Detection.md](../../../algorithms/Chromosome_Analysis/Aneuploidy_Detection.md)
