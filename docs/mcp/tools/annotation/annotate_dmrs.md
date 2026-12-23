# annotate_dmrs

Label DMRs with overlapping features.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `annotate_dmrs` |
| **Method ID** | `EpigeneticsAnalyzer.AnnotateDMRs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Replace the annotation of every DMR (e.g. from find_dmrs) that overlaps a feature with the id of the first overlapping feature; features are half-open [start, end), DMRs inclusive [start, end]. Other regions are returned unchanged.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L915](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L915)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `regions` | object[] | Yes | Differentially methylated regions |
| `genes` | object[] | Yes | Feature intervals (id, start, end; half-open) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `regions` | object[] | The input regions with annotation replaced where a feature overlaps |

## Errors

| Code | Message |
|------|---------|
| 1001 | regions and genes are required |

## Examples

### Example 1: One overlapping gene

**Request:**
```json
{"regions": [{"start": 100, "end": 200, "meanDifference": 0.5, "pValue": 0.001, "cpGCount": 4, "annotation": "Hypermethylated", "qValue": 0.002}], "genes": [{"id": "TP53", "start": 150, "end": 400}]}
```

**Response:**
```json
{"regions": [{"start": 100, "end": 200, "meanDifference": 0.5, "pValue": 0.001, "cpGCount": 4, "annotation": "TP53", "qValue": 0.002}]}
```

## Performance

- **Time Complexity:** O(regions * genes)

## See Also

- [find_dmrs](find_dmrs.md)
