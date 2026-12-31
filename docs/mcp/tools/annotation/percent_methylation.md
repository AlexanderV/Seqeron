# percent_methylation

methylKit percMethylation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `percent_methylation` |
| **Method ID** | `EpigeneticsAnalyzer.PercentMethylation` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

methylKit percMethylation: 100 · numCs / (numCs + numTs) of every united site and sample. Null = coverage 0 (R's NaN). Row ids 'chr.start.end' on request.

Equals methylKit 1.28.0 percMethylation (R 4.3.3) on the oracle sites of six samples (coverage 0 gives NaN).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MethylationQc.cs#L114](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MethylationQc.cs#L114)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sampleIds` | array of string | Yes | Sample ids (column names) |
| `sites` | array of object | Yes | United sites with the counts of every sample |
| `rowIds` | boolean | No | Return the row ids chr.start.end |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sampleIds` | array of string |  |
| `rowIds` | array of string |  |
| `percent` | array of array of integer |  |

## Errors

| Code | Message |
|------|---------|
| 1001 | every site needs numCs and numTs. |
| 1001 | Every site needs one numCs and one numTs per sample. |

## Examples

### Example 1: Three samples, six sites, with row ids

**Request:**
```json
{"sampleIds": ["S1", "S2", "S3"], "sites": [{"chromosome": "chr1", "start": 1000, "end": 1000, "numCs": [2, 10, 18], "numTs": [18, 10, 2]}, {"chromosome": "chr1", "start": 1010, "end": 1010, "numCs": [5, 12, 15], "numTs": [15, 8, 5]}, {"chromosome": "chr1", "start": 1020, "end": 1020, "numCs": [0, 0, 20], "numTs": [20, 20, 0]}, {"chromosome": "chr1", "start": 1030, "end": 1030, "numCs": [8, 9, 10], "numTs": [12, 11, 10]}, {"chromosome": "chr1", "start": 1040, "end": 1040, "numCs": [15, 5, 3], "numTs": [5, 15, 17]}, {"chromosome": "chr1", "start": 1050, "end": 1050, "numCs": [19, 2, 1], "numTs": [1, 18, 19]}], "rowIds": true}
```

**Response:**
```json
{"sampleIds": ["S1", "S2", "S3"], "rowIds": ["chr1.1000.1000", "chr1.1010.1010", "chr1.1020.1020", "chr1.1030.1030", "chr1.1040.1040", "chr1.1050.1050"], "percent": [[10, 50, 90], [25, 60, 75], [0, 0, 100], [40, 45, 50], [75, 25, 15], [95, 10, 5]]}
```

## Performance

Single call; no external data except the embedded tables.
