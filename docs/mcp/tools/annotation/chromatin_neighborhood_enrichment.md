# chromatin_neighborhood_enrichment

Fold enrichment of chromatin states around anchor positions (ChromHMM `NeighborhoodEnrichment`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `chromatin_neighborhood_enrichment` |
| **Method ID** | `EpigeneticsAnalyzer.NeighborhoodEnrichment` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Columns run from -left*spacing to +right*spacing in the orientation of the anchor strand. Matches the jar's tables.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Analysis.cs#L289](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Analysis.cs#L289)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | array | Yes | Segmentation rows `{chromosome, start, end, state}`; `state` is the 1-based ChromHMM state number (E1 = 1) |
| `anchors` | array | Yes | `{chromosome, position, strand, signal?}` |
| `binSize` | integer | No | `-b` (200) |
| `left` | integer | No | `-l` (10) |
| `right` | integer | No | `-r` (10) |
| `spacing` | integer | No | `-s` (bin size) |
| `useStrand` | boolean | No | false = `-nostrand` |
| `useSignal` | boolean | No | `-signal` |
| `anchorOffset` | integer | No | `-o` (0) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `states` | integer[] | 1-based state of every row |
| `offsets` | integer[] | bp relative to the anchor |
| `foldEnrichment` | (number\|null)[][] | [row][column]; null when no anchor falls on a segmented bin |

## Errors

- No anchor chromosome matches, or an invalid strand (`ArgumentException`)

## Examples

### Example 1

**Request:**
```json
{"segments": [{"chromosome": "chr1", "start": 0, "end": 800, "state": 1}, {"chromosome": "chr1", "start": 800, "end": 2000, "state": 2}], "anchors": [{"chromosome": "chr1", "position": 800}], "left": 1, "right": 0}
```

**Response:**
```json
{"states": [1, 2], "offsets": [-200, 0], "foldEnrichment": [[2.5, 0], [0, 1.6666666666666667]]}
```

## Performance

- **Time Complexity:** O(input size x states)
