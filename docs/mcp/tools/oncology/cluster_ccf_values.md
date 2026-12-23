# cluster_ccf_values

Group cancer cell fractions into mutation clusters (candidate clones).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `cluster_ccf_values` |
| **Title** | Oncology — Cluster CCF Values |
| **Method ID** | `OncologyAnalyzer.ClusterCcfValues` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ClusterCcfValues` |
| **Backing unit** | ONCO-CCF-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Fits mutation clusters to the CCF values and reports the centroid of each cluster, the cluster every input value was assigned to (in input order) and the index of the cluster with the highest centroid, which is the clonal cluster.

Give either `clusterCount` (an exact number of clusters) or both `minClusters` and `maxClusters` (a range to search); supplying both forms, or only one end of the range, is rejected.

Every value must be finite and non-negative.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.ClusterCcfValues`)
- Library member: [OncologyAnalyzer.Clonality.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Clonality.cs) (`OncologyAnalyzer.ClusterCcfValues`)
- Algorithm doc: [Cancer_Cell_Fraction_Estimation.md](../../../algorithms/Oncology/Cancer_Cell_Fraction_Estimation.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CCF-001-Evidence.md](../../../Evidence/ONCO-CCF-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S054 / D054 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `ccfValues` | array | Yes | Cancer cell fractions to cluster; each must be a finite, non-negative value. |
| `clusterCount` | integer | No | Exact number of clusters (>= 1, <= the number of values). Give this OR the min/max range, not both. |
| `minClusters` | integer | No | Smallest cluster count of the search range (>= 1). Give minClusters AND maxClusters, or clusterCount. |
| `maxClusters` | integer | No | Largest cluster count of the search range (>= minClusters, <= the number of values). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `centroids` | array | Cluster centroids, in cluster-index order. |
| `assignments` | array | Cluster index of each input value, in input order. |
| `clonalClusterIndex` | integer | Index of the cluster with the highest centroid. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Both clusterCount and the min/max range were given, or only one end of the range. |
| 1001 | The cluster count is below 1 or above the number of values. |
| 1001 | A value is not finite, or is negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Two clusters: a clonal one near 0.98 and a subclone near 0.50

**User Prompt:**
> Cluster these CCFs into two clones: 1.0, 0.98, 0.96, 0.50, 0.48, 0.52.

**Expected Tool Call:**

```json
{
  "tool": "cluster_ccf_values",
  "arguments": {
    "ccfValues": [
      1.0,
      0.98,
      0.96,
      0.5,
      0.48,
      0.52
    ],
    "clusterCount": 2
  }
}
```

**Response:**

```json
{
  "centroids": [
    0.98,
    0.5
  ],
  "assignments": [
    0,
    0,
    0,
    1,
    1,
    1
  ],
  "clonalClusterIndex": 0
}
```

TestSpec D054 (ONCO-CCF-001 M6): the two centroids are the means 0.98 and 0.50 of the two groups, and the clonal cluster is the one at 0.98.

## Performance

- **Time Complexity:** O(n x k x iterations)
- **Space Complexity:** O(n + k)

## References

- Roth, A. et al. (2014). PyClone: statistical inference of clonal population structure in cancer. *Nature Methods* 11(4):396-398.
- Landau, D. A. et al. (2013). Evolution and impact of subclonal mutations in chronic lymphocytic leukemia. *Cell* 152(4):714-726.

## See Also

- [estimate_ccf](estimate_ccf.md)
- [infer_subclones](infer_subclones.md)
- [reconstruct_phylogeny](reconstruct_phylogeny.md)
