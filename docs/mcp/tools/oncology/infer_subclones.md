# infer_subclones

Number of distinct clones a CCF clustering holds (clone richness).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `infer_subclones` |
| **Title** | Oncology — Infer Subclones |
| **Method ID** | `OncologyAnalyzer.InferSubclones` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.InferSubclones` |
| **Backing unit** | ONCO-HETERO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Counts the distinct cluster indices that appear in the assignment vector, i.e. the clones the clustering really supports. A cluster that was fitted but to which no mutation was assigned does not count, so the richness can be lower than the number of centroids.

The clustering is supplied as data, so the result of `cluster_ccf_values` can be round-tripped straight into this tool (Evidence rule 6).

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.InferSubclones`)
- Library member: [OncologyAnalyzer.PhylogenyHeterogeneity.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs) (`OncologyAnalyzer.InferSubclones`)
- Algorithm doc: [Tumor_Heterogeneity_Analysis.md](../../../algorithms/Oncology/Tumor_Heterogeneity_Analysis.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-HETERO-001-Evidence.md](../../../Evidence/ONCO-HETERO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S137 / D137 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `ccfClusters` | object | Yes | A CCF clustering, e.g. the result of cluster_ccf_values. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `subcloneCount` | integer | Distinct clusters the mutations were assigned to. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The clustering is missing, or an assignment names a cluster the centroid list does not hold. |
| 1001 | A centroid is not finite, or is negative. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Three occupied clusters

**Expected Tool Call:**

```json
{
  "tool": "infer_subclones",
  "arguments": {
    "ccfClusters": {
      "centroids": [
        0.2,
        0.5,
        0.9
      ],
      "assignments": [
        0,
        1,
        2
      ],
      "clonalClusterIndex": 2
    }
  }
}
```

**Response:**

```json
{
  "subcloneCount": 3
}
```

TestSpec D137 (ONCO-HETERO-001 M8).

### Example 2: An empty cluster does not count

**Expected Tool Call:**

```json
{
  "tool": "infer_subclones",
  "arguments": {
    "ccfClusters": {
      "centroids": [
        0.2,
        0.5,
        0.9
      ],
      "assignments": [
        0,
        0,
        2
      ],
      "clonalClusterIndex": 2
    }
  }
}
```

**Response:**

```json
{
  "subcloneCount": 2
}
```

TestSpec D137 (ONCO-HETERO-001 B2): three centroids were fitted but no mutation sits in the middle cluster, so the richness is 2.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(k)

## References

- Roth, A. et al. (2014). PyClone: statistical inference of clonal population structure in cancer. *Nature Methods* 11(4):396-398.
- Martinez, P. et al. (2017). Dissecting the evolutionary landscape of intratumour heterogeneity. *Annals of Oncology* 28(2):288-294.

## See Also

- [cluster_ccf_values](cluster_ccf_values.md)
- [clone_shannon_diversity](clone_shannon_diversity.md)
