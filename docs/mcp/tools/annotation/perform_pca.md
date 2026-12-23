# perform_pca

Project samples onto the first two principal components.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `perform_pca` |
| **Method ID** | `TranscriptomeAnalyzer.PerformPCA` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Principal component analysis of the samples: the `topGenes` genes with the highest variance are centred (not scaled) and
decomposed by singular value decomposition, as DESeq2 `plotPCA(ntop = 500)` does with R `prcomp`. Returns the first two scores
of every sample and the share of the variance of the selected genes that each component explains. The sign of a component is
arbitrary; here its largest loading is positive. Use values on a log scale, otherwise a few highly expressed genes dominate.
A single sample projects to the origin.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.cs#L1374](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs#L1374)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | array | Yes | Per-sample `{ sampleId, expression[] }` (equal length) |
| `topGenes` | integer | No | Number of top-variable genes to use (default 500) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `points[].sampleId` | string | Sample id |
| `points[].pc1` | number | PC1 score |
| `points[].pc2` | number | PC2 score |
| `explainedVarianceRatio` | number[] | Share of the variance explained by PC1 and PC2 |

## Errors

| Code | Message |
|------|---------|
| 1001 | samples cannot be null |
| 1001 | samples cannot be empty. |
| 1001 | All sample expression vectors must have the same length |

## Examples

### Example 1: Two contrasting samples

`A = [4,4,4,4]`, `B = [0,0,0,0]` lie at ±½ of their distance 8 on the only component:

**Response:**
```json
{ "points": [ { "sampleId": "A", "pc1": 4, "pc2": 0 }, { "sampleId": "B", "pc1": -4, "pc2": 0 } ], "explainedVarianceRatio": [1, 0] }
```

### Example 2: Single sample

A single sample projects to the origin:

**Response:**
```json
{ "points": [ { "sampleId": "A", "pc1": 0, "pc2": 0 } ], "explainedVarianceRatio": [0] }
```

## Performance

- **Time Complexity:** O(s · g + min(s, t)² · max(s, t)) per sweep for s samples, g genes and t = topGenes
- **Space Complexity:** O(s · t)

## See Also

- [cluster_genes_by_expression](cluster_genes_by_expression.md) — correlation-based gene clustering
- [rnaseq_quality_metrics](rnaseq_quality_metrics.md) — library QC metrics
