# chromatin_overlap_enrichment

Fold enrichment of chromatin states for external annotations (ChromHMM `OverlapEnrichment`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `chromatin_overlap_enrichment` |
| **Method ID** | `EpigeneticsAnalyzer.OverlapEnrichment` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

(annotation in state / annotation total) / (genome in state). Overlapping intervals of an annotation are merged and counted at base resolution unless `multiCount`/`useSignal`; with `center`, -log10 p-values (hypergeometric, or binomial with multiCount/useSignal; capped at 300). Matches the jar's tables.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Analysis.cs#L137](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Analysis.cs#L137)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | array | Yes | Segmentation rows `{chromosome, start, end, state}`; `state` is the 1-based ChromHMM state number (E1 = 1) |
| `annotations` | array | Yes | `{name, intervals:[{chromosome,start,end,signal?}]}` (BED coordinates) |
| `binSize` | integer | No | `-b` (200) |
| `center` | boolean | No | `-center` |
| `multiCount` | boolean | No | `-multicount` |
| `useSignal` | boolean | No | `-signal` |
| `baseResolution` | boolean | No | false = `-binres` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `states` | integer[] | 1-based state of every row |
| `categories` | string[] | Annotation names |
| `genomePercent` | number[] | % of bins per state |
| `foldEnrichment` | number[][] | [row][category] |
| `categoryGenomePercent` | number[] | The jar's `Base` row |
| `negativeLog10PValue` | number[][]\|null | With `center` only |

## Errors

- Invalid or unaligned segments, or an annotation that overlaps no segment (`ArgumentException`)

## Examples

### Example 1

**Request:**
```json
{"segments": [{"chromosome": "chr1", "start": 0, "end": 800, "state": 1}, {"chromosome": "chr1", "start": 800, "end": 2000, "state": 2}], "annotations": [{"name": "x", "intervals": [{"chromosome": "chr1", "start": 0, "end": 100}]}]}
```

**Response:**
```json
{"states": [1, 2], "categories": ["x"], "genomePercent": [40, 60], "foldEnrichment": [[2.5], [0]], "categoryGenomePercent": [5], "negativeLog10PValue": null}
```

## Performance

- **Time Complexity:** O(input size x states)
