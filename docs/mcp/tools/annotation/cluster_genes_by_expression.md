# cluster_genes_by_expression

Cluster genes by expression-profile correlation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `cluster_genes_by_expression` |
| **Method ID** | `TranscriptomeAnalyzer.ClusterGenesByExpression` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Clusters genes by average-linkage hierarchical clustering with the distance `1 - r` (Pearson correlation of the expression
profiles; Eisen et al. 1998) and cuts the tree into `numClusters` clusters, as R
`cutree(hclust(as.dist(1 - cor(t(x))), "average"), k)`. With `correlationThreshold`, clusters whose mean correlation with
each other is below it are not joined, so more clusters can remain. Each cluster reports its member genes, mean
within-cluster correlation (0 for a single gene) and as representative the gene with the highest mean correlation to the
others. With `functionalGeneSets` the sets over-represented in a cluster (adjusted p < 0.05, all given genes as background)
are listed as its functions. A constant profile has correlation 0 with every gene.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.cs#L1316](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs#L1316)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `geneProfiles` | array | Yes | Per-gene `{ geneId, expression[] }` |
| `numClusters` | integer | No | Number of clusters to form (default 5) |
| `correlationThreshold` | number | No | Smallest mean correlation at which two clusters are joined (default: no limit) |
| `functionalGeneSets` | array | No | Gene sets `{ pathwayId, pathwayName, genes[] }` for `enrichedFunctions` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `clusters[].clusterId` | integer | Cluster id |
| `clusters[].genes` | string[] | Member gene ids |
| `clusters[].meanCorrelation` | number | Mean within-cluster correlation |
| `clusters[].representativeGene` | string | Representative gene |
| `clusters[].enrichedFunctions` | string[] | Over-represented gene sets, by p-value |

## Errors

| Code | Message |
|------|---------|
| 1001 | geneProfiles cannot be null |
| 1001 | numClusters must be positive |
| 1001 | Profiles must have the same length |

## Examples

### Example 1: Two correlation clusters

G1/G3 (positively correlated) cluster together; G2/G4 form the other cluster:

**Response:**
```json
{ "clusters": [ { "genes": ["G1", "G3"] }, { "genes": ["G2", "G4"] } ] }
```

## Performance

- **Time Complexity:** O(g² · s) for g genes, s samples
- **Space Complexity:** O(g²) (distance matrix)

## See Also

- [pearson_correlation](pearson_correlation.md) — pairwise correlation
- [build_coexpression_network](build_coexpression_network.md) — correlation-thresholded network
