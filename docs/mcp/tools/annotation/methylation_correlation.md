# methylation_correlation

methylKit getCorrelation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `methylation_correlation` |
| **Method ID** | `EpigeneticsAnalyzer.GetCorrelation` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

methylKit getCorrelation: pairwise correlation of the samples' methylation fractions over the united sites (R cor with use='na.or.complete'): 'pearson' (default), 'kendall' (tau-b) or 'spearman'.

Equals methylKit getCorrelation (pearson, kendall, spearman; pairwise complete observations) to 1e-12.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MethylationQc.cs#L136](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MethylationQc.cs#L136)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sampleIds` | array of string | Yes | Sample ids |
| `sites` | array of object | Yes | United sites |
| `method` | string | No | 'pearson' (default), 'kendall' or 'spearman' |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sampleIds` | array of string |  |
| `correlation` | array of array of number |  |

## Errors

| Code | Message |
|------|---------|
| 1001 | method must be one of: 'pearson', 'kendall', 'spearman' |
| 1001 | Every site needs one numCs and one numTs per sample. |

## Examples

### Example 1: Spearman correlation of three samples

**Request:**
```json
{"sampleIds": ["S1", "S2", "S3"], "sites": [{"chromosome": "chr1", "start": 1000, "end": 1000, "numCs": [2, 10, 18], "numTs": [18, 10, 2]}, {"chromosome": "chr1", "start": 1010, "end": 1010, "numCs": [5, 12, 15], "numTs": [15, 8, 5]}, {"chromosome": "chr1", "start": 1020, "end": 1020, "numCs": [0, 0, 20], "numTs": [20, 20, 0]}, {"chromosome": "chr1", "start": 1030, "end": 1030, "numCs": [8, 9, 10], "numTs": [12, 11, 10]}, {"chromosome": "chr1", "start": 1040, "end": 1040, "numCs": [15, 5, 3], "numTs": [5, 15, 17]}, {"chromosome": "chr1", "start": 1050, "end": 1050, "numCs": [19, 2, 1], "numTs": [1, 18, 19]}], "method": "spearman"}
```

**Response:**
```json
{"sampleIds": ["S1", "S2", "S3"], "correlation": [[1, -0.08571428571428572, -1], [-0.08571428571428572, 1, 0.08571428571428572], [-1, 0.08571428571428572, 1]]}
```

## Performance

Single call; no external data except the embedded tables.
