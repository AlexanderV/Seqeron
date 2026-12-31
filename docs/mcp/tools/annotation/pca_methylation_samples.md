# pca_methylation_samples

methylKit PCASamples (R prcomp).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `pca_methylation_samples` |
| **Method ID** | `EpigeneticsAnalyzer.PcaSamples` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

methylKit PCASamples: R prcomp of the methylation fractions (NA sites dropped, low-variation sites removed as in cluster_methylation_samples). transpose=true (default) makes the samples the observations. Returns sdev, proportion and cumulative proportion of variance, rotation and scores. The sign of a component is arbitrary (largest absolute loading positive here).

Equals methylKit PCASamples prcomp sdev, importance, rotation and scores (sign-aligned), R 4.3.3.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MethylationQc.cs#L291](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MethylationQc.cs#L291)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sampleIds` | array of string | Yes | Sample ids |
| `sites` | array of object | Yes | United sites |
| `scale` | boolean | No | Scale the variables to unit variance |
| `center` | boolean | No | Centre the variables |
| `transpose` | boolean | No | Samples are the observations |
| `sdFilter` | boolean | No | Remove low-variation sites |
| `sdThreshold` | number | No | Quantile (default 0.5) or standard-deviation cut-off |
| `filterByQuantile` | boolean | No | Interpret sdThreshold as a quantile |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `standardDeviations` | array of number |  |
| `proportionOfVariance` | array of number |  |
| `cumulativeProportion` | array of number |  |
| `rotation` | array of array of number |  |
| `scores` | array of array of number |  |

## Errors

| Code | Message |
|------|---------|
| 1001 | PCA needs at least two observations and one variable. |
| 1001 | Cannot rescale a constant/zero column to unit variance (prcomp). |

## Examples

### Example 1: PCA of four samples, scaled and centred, no variation filter

**Request:**
```json
{"sampleIds": ["A1", "A2", "B1", "B2"], "sites": [{"chromosome": "chr1", "start": 100, "end": 100, "numCs": [3, 5, 25, 28], "numTs": [27, 25, 5, 2]}, {"chromosome": "chr1", "start": 107, "end": 107, "numCs": [4, 8, 22, 27], "numTs": [26, 22, 8, 3]}, {"chromosome": "chr1", "start": 114, "end": 114, "numCs": [25, 3, 6, 20], "numTs": [5, 27, 24, 10]}, {"chromosome": "chr1", "start": 121, "end": 121, "numCs": [2, 28, 4, 7], "numTs": [28, 2, 26, 23]}, {"chromosome": "chr1", "start": 128, "end": 128, "numCs": [20, 22, 5, 3], "numTs": [10, 8, 25, 27]}, {"chromosome": "chr1", "start": 135, "end": 135, "numCs": [7, 9, 26, 24], "numTs": [23, 21, 4, 6]}, {"chromosome": "chr1", "start": 142, "end": 142, "numCs": [27, 2, 8, 10], "numTs": [3, 28, 22, 20]}, {"chromosome": "chr1", "start": 149, "end": 149, "numCs": [10, 12, 15, 2], "numTs": [20, 18, 15, 28]}, {"chromosome": "chr1", "start": 156, "end": 156, "numCs": [6, 25, 3, 29], "numTs": [24, 5, 27, 1]}, {"chromosome": "chr1", "start": 163, "end": 163, "numCs": [18, 4, 21, 9], "numTs": [12, 26, 9, 21]}], "sdFilter": false}
```

**Response:**
```json
{"standardDeviations": [2.095817605002521, 1.8586109835675344, 1.4673492352959532, 0], "proportionOfVariance": [0.4392451433438503, 0.34544347882378784, 0.2153113778323619, 0], "cumulativeProportion": [0.4392451433438503, 0.7846886221676381, 1, 1], "rotation": [[-0.47340184009001485, -0.06013587140057008, 0.03805694901524338, 0], [-0.46523868872084184, -0.11936430167057432, -0.004754798815462421, 0], [-0.02769130168442573, 0.33994367971267114, -0.5267572879458765, 0], [0.23654301264089067, -0.462768431191288, 0.08191563823072653, 0], [0.4768266475178685, -0.01580753663396658, -0.014505150321382434, 0], [-0.46315732508574786, -0.04056073822568781, 0.15551282820542356, 0], [0.10822937208907522, 0.47684831325146554, -0.27519844055738674, 0], [0.17815462892981762, 0.08994914091914724, 0.6218630005057094, 0], [-0.03625295889709105, -0.43815008699750746, -0.39212094108402784, 0], [-0.12680279931479302, 0.47230689380435936, 0.27155920843700493, 0]], "scores": [[1.6426334446526065, 2.1972057299521834, -0.7161026151575448, 0], [1.9577017626169857, -2.12264263988538, 0.3968919825732071, 0], [-1.512672670533287, 0.6793772793451146, 1.8534275353764276, 0], [-2.087662536736305, -0.7539403694119179, -1.534216902792089, 0]]}
```

## Performance

Single call; no external data except the embedded tables.
