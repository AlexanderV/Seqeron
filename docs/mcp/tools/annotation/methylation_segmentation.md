# methylation_segmentation

methylKit methSeg (fastseg + mclust).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `methylation_segmentation` |
| **Method ID** | `EpigeneticsAnalyzer.MethSeg` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

methylKit methSeg: fastseg segmentation (local t-statistic breakpoints, type 1 or 2) of the methylation (percent) or methylation-difference track of every chromosome, then BIC-selected univariate Gaussian mixture (mclust, 1-9 components, models E / V) of the segment means giving seg.group; optional joining of neighbouring segments of one group. Sites must be sorted per chromosome (unsorted input is sorted). More than 2000 segments need mclustSubset (R draws a random subset). num.mark = endRow - startRow as in R.

Equals methylKit 1.28.0 methSeg (fastseg 1.48.0, mclust 6.1.4, R 4.3.3) on 8 configurations (types 1 / 2, join.neighbours, G / modelNames, eps, segMedianT).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MethylationSegmentation.cs#L91](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MethylationSegmentation.cs#L91)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sites` | array of object | Yes | Scored sites: percent methylation (100*numCs/coverage) or meth.diff; NaN = NA |
| `id` | string | No | Score column name reported in every segment (meth or meth.diff) |
| `joinNeighbours` | boolean | No | join.neighbours: merge neighbouring segments of one group |
| `fastsegType` | integer | No | fastseg type: 1 or 2 (segmentCyberT) |
| `alpha` | number | No | fastseg alpha: fraction in (0,1) or integer count |
| `segMedianT` | array or null | No | fastseg segMedianT (one value v = ±|v|; null = median ± 1.5 sd; 0,0 = no merging) |
| `minSeg` | integer | No | fastseg minSeg |
| `eps` | number or null | No | fastseg eps (null = 0, the fastseg() default) |
| `delta` | integer | No | fastseg delta |
| `maxInt` | integer | No | fastseg maxInt |
| `cyberWeight` | number | No | fastseg cyberWeight |
| `mclustGroups` | array or null | No | Mclust G (default 1-9) |
| `mclustModels` | array or null | No | Mclust modelNames: 'E' and / or 'V' |
| `mclustSubset` | array or null | No | 1-based segments that initialise mclust (required above 2000 segments) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (array) | array of object |  |

## Errors

| Code | Message |
|------|---------|
| 1001 | segmentation requires at least two ranges. |
| 1001 | no chromosome has at least two ranges. |
| 1001 | Alpha must be either between 0 and 1 or an integer greater than 1. |

## Examples

### Example 1: 115 sites of one chromosome with five plateaus (10, 85, 10, 60, 15 percent)

**Request:**
```json
{"sites": [{"chromosome": "chr1", "start": 1033, "end": 1033, "score": 14.389}, {"chromosome": "chr1", "start": 1067, "end": 1067, "score": 9.422}, {"chromosome": "chr1", "start": 1084, "end": 1084, "score": 6.216}, {"chromosome": "chr1", "start": 1121, "end": 1121, "score": 9.709}, {"chromosome": "chr1", "start": 1137, "end": 1137, "score": 5.129}, {"chromosome": "chr1", "start": 1161, "end": 1161, "score": 5.702}, {"chromosome": "chr1", "start": 1200, "end": 1200, "score": 13.716}, {"chromosome": "chr1", "start": 1207, "end": 1207, "score": 11.145}, {"chromosome": "chr1", "start": 1237, "end": 1237, "score": 15.577}, {"chromosome": "chr1", "start": 1252, "end": 1252, "score": 11.478}, {"chromosome": "chr1", "start": 1290, "end": 1290, "score": 4.758}, {"chromosome": "chr1", "start": 1297, "end": 1297, "score": 6.282}, {"chromosome": "chr1", "start": 1317, "end": 1317, "score": 11.195}, {"chromosome": "chr1", "start": 1351, "end": 1351, "score": 7.916}, {"chromosome": "chr1", "start": 1368, "end": 1368, "score": 10.229}, {"chromosome": "chr1", "start": 1391, "end": 1391, "score": 9.997}, {"chromosome": "chr1", "start": 1401, "end": 1401, "score": 9.488}, {"chromosome": "chr1", "start": 1423, "end": 1423, "score": 8.881}, {"chromosome": "chr1", "start": 1463, "end": 1463, "score": 15.948}, {"chromosome": "chr1", "start": 1473, "end": 1473, "score": 12.494}, {"chromosome": "chr1 ... (abridged)
```

**Response:**
```json
[{"chromosome": "chr1", "start": 1033, "end": 1578, "id": "meth", "numMark": 24, "segMean": 9.93744, "startRow": 1, "endRow": 25, "segGroup": "1"}, {"chromosome": "chr1", "start": 1584, "end": 2038, "id": "meth", "numMark": 24, "segMean": 84.9084, "startRow": 26, "endRow": 50, "segGroup": "2"}, {"chromosome": "chr1", "start": 2067, "end": 3404, "id": "meth", "numMark": 64, "segMean": 30.873523076923078, "startRow": 51, "endRow": 115, "segGroup": "1"}]
```

## Performance

Single call; no external data except the embedded tables.
