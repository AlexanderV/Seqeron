# binarize_read_counts

ChromHMM Poisson binarization of read counts.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `binarize_read_counts` |
| **Method ID** | `EpigeneticsAnalyzer.BinarizeReadCounts` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Binarize per-bin read counts of one mark with ChromHMM's Poisson background (BinarizeSignal/BinarizeBed): present when the count reaches the largest t with P(X >= t) >= poissonThreshold, X ~ Poisson(mean count, or the control-scaled mean). Output 0/1, 2 for missing bins (count -1).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.cs#L649](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.cs#L649)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `counts` | integer[] | Yes | Read count per bin; -1 = missing |
| `control` | array or null | No | Control read counts per bin (same length) |
| `poissonThreshold` | number | No | Poisson tail probability (-p, default 0.0001) |
| `strictThreshold` | boolean | No | Require a tail probability strictly below the threshold (-strictthresh) (default false) |
| `pseudocountControl` | integer | No | Pseudocount added to every control bin (-u) (default 1) |
| `flankWidthControl` | integer | No | Half-width of the control smoothing window in bins (-w) (default 5) |
| `foldThreshold` | number | No | Also require count >= fold x lambda (-f; 0 = off) (default 0) |
| `signalThreshold` | number | No | Also require count >= this value (-g; 0 = off) (default 0) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `calls` | integer[] | 0 absent, 1 present, 2 missing |

## Errors

| Code | Message |
|------|---------|
| 1001 | A count must be >= 0, or -1 for a missing bin |
| 1001 | The Poisson tail probability must lie in (0, 1) |
| 1001 | The control track must have one count per bin |

## Examples

### Example 1: One enriched bin

**Request:**
```json
{"counts": [-1, 0, 20, 0]}
```

**Response:**
```json
{"calls": [2, 0, 1, 0]}
```

## Performance

- **Time Complexity:** O(n)

## See Also

- [segment_chromatin_states](segment_chromatin_states.md)
