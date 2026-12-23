# summarize_ccf_cluster

Per-sample centroid and population standard deviation of one mutation cluster.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `summarize_ccf_cluster` |
| **Title** | Oncology — Summarize CCF Cluster |
| **Method ID** | `OncologyAnalyzer.CcfClusterSummary.FromMembers` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.SummarizeCcfCluster` |
| **Backing unit** | ONCO-PHYLO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Reduces the member mutations of a cluster to the two per-sample quantities LICHeE needs for its robustness and sum-rule tests: the mean CCF and the **population** standard deviation, with divisor n rather than n-1, which is what LICHeE's `recomputeCentroidAndStdDev` uses.

At least one member is required and every member must carry one value per sample.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.SummarizeCcfCluster`)
- Library member: [OncologyAnalyzer.PhylogenyHeterogeneity.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs) (`OncologyAnalyzer.CcfClusterSummary.FromMembers`)
- Algorithm doc: [Tumor_Phylogeny_Reconstruction.md](../../../algorithms/Oncology/Tumor_Phylogeny_Reconstruction.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-PHYLO-001-Evidence.md](../../../Evidence/ONCO-PHYLO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S181 / D181 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `memberCcfs` | array | Yes | One cancer-cell-fraction vector per member mutation; at least one member, and every member carries one value per sample. |
| `id` | integer | No | Cluster identifier to label the summary with; default 0. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `id` | integer | The cluster identifier the summary is labelled with. |
| `centroid` | array | Per-sample mean of the member CCFs. |
| `standardDeviation` | array | Per-sample population standard deviation (divisor n). |
| `memberCount` | integer | Members the summary was computed from. |

## Errors

| Code | Message |
|------|---------|
| 1001 | No member was given, or a member vector is missing. |
| 1001 | The members do not all carry the same number of samples. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Three members in two samples

**User Prompt:**
> Summarize a cluster whose members have CCFs (0.90, 0.30), (1.00, 0.20) and (0.80, 0.40).

**Expected Tool Call:**

```json
{
  "tool": "summarize_ccf_cluster",
  "arguments": {
    "memberCcfs": [
      [
        0.9,
        0.3
      ],
      [
        1.0,
        0.2
      ],
      [
        0.8,
        0.4
      ]
    ]
  }
}
```

**Response:**

```json
{
  "id": 0,
  "centroid": [
    0.9,
    0.30000000000000004
  ],
  "standardDeviation": [
    0.0816496580927726,
    0.0816496580927726
  ],
  "memberCount": 3
}
```

TestSpec D181 (ONCO-PHYLO-001 M12): the means are 0.90 and 0.30 and the population standard deviation is sqrt(0.02/3) = 0.08165 in both samples. The second centroid shows the usual binary floating-point representation of 0.3.

## Performance

- **Time Complexity:** O(members x samples)
- **Space Complexity:** O(samples)

## References

- Popic, V. et al. (2015). Fast and scalable inference of multi-sample cancer lineages (LICHeE). *Genome Biology* 16:91.

## See Also

- [reconstruct_phylogeny_from_cluster_summaries](reconstruct_phylogeny_from_cluster_summaries.md)
- [cluster_ccf_values](cluster_ccf_values.md)
