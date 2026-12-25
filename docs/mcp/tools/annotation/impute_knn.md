# impute_knn

k-nearest-neighbour imputation (Bioconductor impute.knn).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `impute_knn` |
| **Method ID** | `EpigeneticsAnalyzer.ImputeKnn` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

k-nearest-neighbour imputation of a rows × columns matrix as Bioconductor impute::impute.knn (impute 1.76.0; Troyanskaya 2001): a missing entry takes the mean of that column over the k nearest rows (mean squared difference over the columns both rows observe). Rows with more than rowMax of the columns missing are mean-imputed; more than maxP rows are split by two-means clustering on R's RNG. In Horvath's pipeline rows are CpGs and columns samples. Missing = null.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ImputeKnn.cs#L51](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ImputeKnn.cs#L51)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `matrix` | number?[][] | Yes | Rows × columns matrix (CpGs × samples); null = missing |
| `k` | integer | No | Number of neighbours (impute.knn default 10) |
| `rowMax` | number | No | Largest tolerated fraction of missing entries per row, [0, 1] (default 0.5) |
| `colMax` | number | No | Largest tolerated fraction of missing entries per column, [0, 1] (default 0.8) |
| `maxP` | integer | No | Largest block of rows imputed at once (default 1500) |
| `rngSeed` | integer | No | Seed of R's generator for the clustering branch (default 362436069) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `data` | number?[][] | Imputed matrix, same shape; null only where a column has no value at all |

## Errors

| Code | Message |
|------|---------|
| 1001 | The matrix must be a non-empty rectangular array of rows |
| 1001 | A column has more than colMax missing entries (InvalidOperationException) |
| 1001 | Fewer than k + 1 rows remain after omitting rows with too many missing entries (1001) |

## Examples

### Example 1: R set.seed(5) matrix, k = 3

**Request:**
```json
{"matrix": [[0.2, 0.318, 0.14, 0.595], [0.685, 0.559, 0.48, 0.598], [0.917, null, 0.437, 0.398], [0.284, 0.202, null, null], [0.105, 0.388, 0.142, 0.816], [null, 0.888, 0.955, null], [0.528, 0.555, 0.445, null], [null, null, 0.059, 0.533], [0.957, 0.89, 0.275, 0.929], [0.11, 0.721, 0.031, null], [0.273, 0.211, 0.014, 0.76], [0.491, 0.226, 0.487, 0.069]], "k": 3}
```

**Response:**
```json
{"data": [[0.2, 0.318, 0.14, 0.595], [0.685, 0.559, 0.48, 0.598], [0.917, 0.557, 0.437, 0.398], [0.284, 0.202, 0.213666666666667, 0.474666666666667], [0.105, 0.388, 0.142, 0.816], [0.723333333333333, 0.888, 0.955, 0.7635], [0.528, 0.555, 0.445, 0.355], [0.194333333333333, 0.416666666666667, 0.059, 0.533], [0.957, 0.89, 0.275, 0.929], [0.11, 0.721, 0.031, 0.648], [0.273, 0.211, 0.014, 0.76], [0.491, 0.226, 0.487, 0.069]]}
```

## Performance

- **Complexity:** O(p² · n) for p ≤ maxP rows (all-pairs distances per row with missing values); larger matrices are split by two-means clustering.

## See Also

- [epigenetic_age_cohort](epigenetic_age_cohort.md)
- [hybrid_impute_clock_matrix](hybrid_impute_clock_matrix.md)
