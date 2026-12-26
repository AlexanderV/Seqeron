# segment_chromatin_states

ChromHMM MakeSegmentation of one chromosome.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `segment_chromatin_states` |
| **Method ID** | `EpigeneticsAnalyzer.SegmentChromatinStates` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Segment one chromosome into chromatin states as ChromHMM MakeSegmentation: forward-backward over the binarized bins, each bin takes its maximum-posterior state, equal neighbours are merged. Models: embedded 'Roadmap18' (default; mark order H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3) / 'Roadmap15' (the same without H3K27ac) or ChromHMM model file text. Segments use 1-based state numbers and can be fed to the chromatin_* tools. `many` / `scaleBeta` are the jar's `-many` / `-scalebeta` numerical switches (default: neither, as the jar).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.cs#L392](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.cs#L392)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `bins` | array[] | Yes | Binarized bins in genomic order, one 0/1/2 value per mark in the model's mark order (see marks in the result) |
| `model` | string | No | 'Roadmap18' (default) or 'Roadmap15'; ignored with modelText |
| `modelText` | string or null | No | ChromHMM model file text to use instead of the embedded models |
| `binSize` | integer | No | Bin size in bp (ChromHMM default 200) |
| `chromosome` | string | No | Chromosome name written on the segments (default "chr1") |
| `includePosteriors` | boolean | No | Also return the posterior probability of every state for every bin (default false) |
| `many` | boolean | No | `-many`: numerically stable emission procedure (several hundred marks); default false (the jar's default path) |
| `scaleBeta` | boolean | No | `-scalebeta`: backward variables normalised by their sum, alpha/beta floored at 1e-300; default false |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `marks` | string[] | Mark order of the model |
| `segments` | object[] | 0-based half-open segments, 1-based state |
| `posteriors` | array or null | Per-bin posteriors when requested, else null |

## Errors

| Code | Message |
|------|---------|
| 1001 | Every bin must hold one observation per mark |
| 1001 | An observation must be 0, 1 or 2 |
| 1001 | binSize must be >= 1 |
| 1001 | Unknown model |

## Examples

### Example 1: Three bins

**Request:**
```json
{"bins": [[0, 0, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0]]}
```

**Response:**
```json
{"marks": ["H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K9me3"], "segments": [{"chromosome": "chr1", "start": 0, "end": 600, "state": 16, "stateName": "ReprPC"}]}
```

## Performance

- **Time Complexity:** O(bins * states^2)

## See Also

- [binarize_read_counts](binarize_read_counts.md)
- [predict_roadmap_chromatin_state](predict_roadmap_chromatin_state.md)
- [chromatin_overlap_enrichment](chromatin_overlap_enrichment.md)
