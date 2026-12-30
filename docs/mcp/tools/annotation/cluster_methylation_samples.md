# cluster_methylation_samples

methylKit clusterSamples (R hclust).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `cluster_methylation_samples` |
| **Method ID** | `EpigeneticsAnalyzer.ClusterSamples` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

methylKit clusterSamples: R hclust of the samples on the methylation fractions. Sites with NA are dropped and low-variation sites removed (standard deviation above the quantile sdThreshold, or above sdThreshold itself with filterByQuantile=false). dist 'correlation' (1 − |r|, default), 'euclidean', 'maximum', 'manhattan', 'canberra', 'binary' or 'minkowski' on the column-scaled matrix; method 'ward' (= ward.D, default), 'ward.D2', 'single', 'complete', 'average', 'mcquitty', 'median' or 'centroid'. Merge uses R's coding (negative = sample, positive = earlier step).

Equals methylKit clusterSamples (hclust merge, height, order, dist) for distance x method combinations, R 4.3.3.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MethylationQc.cs#L235](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MethylationQc.cs#L235)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sampleIds` | array of string | Yes | Sample ids |
| `sites` | array of object | Yes | United sites |
| `dist` | string | No | Distance (default 'correlation') |
| `method` | string | No | Agglomeration method (default 'ward') |
| `sdFilter` | boolean | No | Remove low-variation sites |
| `sdThreshold` | number | No | Quantile (default 0.5) or standard-deviation cut-off |
| `filterByQuantile` | boolean | No | Interpret sdThreshold as a quantile |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `labels` | array of string |  |
| `merge` | array of array of integer |  |
| `height` | array of number |  |
| `order` | array of integer |  |
| `distances` | array of number |  |

## Errors

| Code | Message |
|------|---------|
| 1001 | At least two samples are needed to cluster. |
| 1001 | dist must be one of: 'correlation', 'euclidean', 'maximum', 'manhattan', 'canberra', 'binary', 'minkowski' |
| 1001 | method must be one of: 'ward', 'ward.D', 'ward.D2', 'single', 'complete', 'average', 'mcquitty', 'median', 'centroid' |

## Examples

### Example 1: Ward clustering of four samples with the correlation distance, no variation filter

**Request:**
```json
{"sampleIds": ["A1", "A2", "B1", "B2"], "sites": [{"chromosome": "chr1", "start": 100, "end": 100, "numCs": [3, 5, 25, 28], "numTs": [27, 25, 5, 2]}, {"chromosome": "chr1", "start": 107, "end": 107, "numCs": [4, 8, 22, 27], "numTs": [26, 22, 8, 3]}, {"chromosome": "chr1", "start": 114, "end": 114, "numCs": [25, 3, 6, 20], "numTs": [5, 27, 24, 10]}, {"chromosome": "chr1", "start": 121, "end": 121, "numCs": [2, 28, 4, 7], "numTs": [28, 2, 26, 23]}, {"chromosome": "chr1", "start": 128, "end": 128, "numCs": [20, 22, 5, 3], "numTs": [10, 8, 25, 27]}, {"chromosome": "chr1", "start": 135, "end": 135, "numCs": [7, 9, 26, 24], "numTs": [23, 21, 4, 6]}, {"chromosome": "chr1", "start": 142, "end": 142, "numCs": [27, 2, 8, 10], "numTs": [3, 28, 22, 20]}, {"chromosome": "chr1", "start": 149, "end": 149, "numCs": [10, 12, 15, 2], "numTs": [20, 18, 15, 28]}, {"chromosome": "chr1", "start": 156, "end": 156, "numCs": [6, 25, 3, 29], "numTs": [24, 5, 27, 1]}, {"chromosome": "chr1", "start": 163, "end": 163, "numCs": [18, 4, 21, 9], "numTs": [12, 26, 9, 21]}], "sdFilter": false}
```

**Response:**
```json
{"labels": ["A1", "A2", "B1", "B2"], "merge": [[-2, -3], [-1, -4], [1, 2]], "height": [0.42867477803443155, 0.5855256761141252, 0.8223913815309007], "order": [2, 3, 1, 4], "distances": [0.5596078691370912, 0.6434669159927602, 0.5855256761141252, 0.42867477803443155, 0.8112625567986194, 0.6446458752818878]}
```

## Performance

Single call; no external data except the embedded tables.
