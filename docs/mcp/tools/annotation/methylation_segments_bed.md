# methylation_segments_bed

methylKit methSeg2bed.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `methylation_segments_bed` |
| **Method ID** | `EpigeneticsAnalyzer.MethSegToBed` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

methylKit methSeg2bed: BED text of methSeg segments as rtracklayer writes it: track line, chromosome, start-1, end, group, segment mean, strand '.', thickStart, thickEnd and an itemRgb colour ramp gray - green - darkgreen of the scaled segment mean (no name / thick / colour columns when colorRamp is false or there is one segment).

Equals the BED files of methylKit methSeg2bed (rtracklayer export.bed) byte for byte (with / without track line and colours).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MethylationSegmentation.cs#L166](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MethylationSegmentation.cs#L166)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | array of object | Yes | Segments of methylation_segmentation |
| `trackLine` | string or null | No | Track line (null / empty = none) |
| `colorRamp` | boolean | No | Colour the segments |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `bed` | string |  |

## Errors

| Code | Message |
|------|---------|
| 1001 | No segments. |
| 1001 | All segment means are equal: the colour scale is undefined. |

## Examples

### Example 1: Segments of the previous example as BED text

**Request:**
```json
{"segments": [{"chromosome": "chr1", "start": 1033, "end": 1578, "id": "meth", "numMark": 24, "segMean": 9.93744, "startRow": 1, "endRow": 25, "segGroup": "1"}, {"chromosome": "chr1", "start": 1584, "end": 2038, "id": "meth", "numMark": 24, "segMean": 84.9084, "startRow": 26, "endRow": 50, "segGroup": "2"}, {"chromosome": "chr1", "start": 2067, "end": 3404, "id": "meth", "numMark": 64, "segMean": 30.873523076923078, "startRow": 51, "endRow": 115, "segGroup": "1"}]}
```

**Response:**
```json
{"bed": "track name=\"meth segments\" description=\"meth segments\" itemRgb=on\nchr1\t1032\t1578\t1\t9.93744\t.\t1032\t1578\t190,190,190\nchr1\t1583\t2038\t2\t84.9084\t.\t1583\t2038\t0,100,0\nchr1\t2066\t3404\t1\t30.8735230769231\t.\t2066\t3404\t83,226,83\n"}
```

## Performance

Single call; no external data except the embedded tables.
