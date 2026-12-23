# find_cenp_b_boxes

Find CENP-B boxes on both strands.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_cenp_b_boxes` |
| **Method ID** | `ChromosomeAnalyzer.FindCenpBBoxes` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Exact matches of the 17-bp consensus `YTTCGTTGGAARCGGGA` (Masumoto et al. 1989) and, for the reverse strand, of its reverse complement. The
reverse positions come from `ChromosomeAnalyzer.FindReverseCenpBBoxes`.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.AlphaSatellite.cs#L357](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs#L357)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Sequence (not empty). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `forward` | integer[] | 0-based starts of boxes that read forward. |
| `reverse` | integer[] | 0-based starts, on the given strand, of boxes of the other strand. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Example

One box per strand:

```json
{"sequence": "AAATTTCGTTGGAAGCGGGACCCCCTCCCGCTTCCAACGAAA"}
```

**Response:**
```json
{"forward": [3], "reverse": [25]}
```

## References

- [ChromosomeAnalyzer.FindCenpBBoxes](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs#L357)
- [Centromere_Analysis.md](../../../algorithms/Chromosome_Analysis/Centromere_Analysis.md)
