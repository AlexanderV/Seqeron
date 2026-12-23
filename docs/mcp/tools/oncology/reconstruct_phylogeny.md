# reconstruct_phylogeny

Rooted clonal lineage tree of mutation clusters under the LICHeE sum rule.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `reconstruct_phylogeny` |
| **Title** | Oncology — Reconstruct Clonal Phylogeny |
| **Method ID** | `OncologyAnalyzer.ReconstructPhylogeny` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ReconstructPhylogeny` |
| **Backing unit** | ONCO-PHYLO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Builds the LICHeE constraint network over the clusters and searches for a spanning tree in which every parent's cancer cell fraction is at least the sum of its children's, in every sample, within the error margin `tolerance`. A synthetic germline root (CCF 1 in every sample) is added; its id is `rootId` and it is no cluster of its own.

The result also carries the LICHeE diagnostics: the `tolerance` used, the `errorScore` of the chosen tree, how many valid trees the search found, whether the complete-network fallback was needed, and the ids of any clusters dropped as not robust.

Every cluster needs a distinct id and the same number of per-sample CCFs. When no tree satisfies the sum rule the call fails rather than returning a partial tree; raise the tolerance or re-cluster the CCFs.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.ReconstructPhylogeny`)
- Library member: [OncologyAnalyzer.PhylogenyHeterogeneity.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs) (`OncologyAnalyzer.ReconstructPhylogeny`)
- Algorithm doc: [Tumor_Phylogeny_Reconstruction.md](../../../algorithms/Oncology/Tumor_Phylogeny_Reconstruction.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-PHYLO-001-Evidence.md](../../../Evidence/ONCO-PHYLO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S166 / D166 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `clusters` | array | Yes | The mutation clusters: a distinct id and one cancer cell fraction per sample, the same number of samples for every cluster. |
| `tolerance` | number | No | LICHeE error margin on the sum rule (>= 0); library default 0.1. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `rootId` | integer | Id of the synthetic germline root, which is no cluster of its own. |
| `clusters` | array | The clusters of the tree. |
| `edges` | array | The parent-to-child edges of the tree. |
| `sampleCount` | integer | Samples each cluster carries a CCF for. |
| `tolerance` | number | The error margin the tree was built with. |
| `errorScore` | number | LICHeE error score of the tree. |
| `validTreeCount` | integer | Valid spanning trees the search found. |
| `usedCompleteNetwork` | boolean | Whether the complete-constraint-network fallback was used. |
| `removedClusterIds` | array | Ids of the clusters removed as not robust. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The tolerance is negative, a cluster id repeats, or the clusters do not all carry the same number of samples. |
| 1001 | A cancer cell fraction is outside [0, 1]. |
| 1002 | No lineage tree satisfies the sum rule (LICHeE Eq. 5) for these CCF clusters at the given tolerance; increase the tolerance or re-cluster the CCFs. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: One clonal cluster with two subclonal children

**User Prompt:**
> Reconstruct the lineage tree of clusters at CCF 1.0, 0.6 and 0.3 in a single sample.

**Expected Tool Call:**

```json
{
  "tool": "reconstruct_phylogeny",
  "arguments": {
    "clusters": [
      {
        "id": 1,
        "ccfPerSample": [
          1.0
        ]
      },
      {
        "id": 2,
        "ccfPerSample": [
          0.6
        ]
      },
      {
        "id": 3,
        "ccfPerSample": [
          0.3
        ]
      }
    ]
  }
}
```

**Response:**

```json
{
  "rootId": -1,
  "clusters": [
    {
      "id": 1,
      "ccfPerSample": [
        1.0
      ]
    },
    {
      "id": 2,
      "ccfPerSample": [
        0.6
      ]
    },
    {
      "id": 3,
      "ccfPerSample": [
        0.3
      ]
    }
  ],
  "edges": [
    {
      "parentId": -1,
      "childId": 1
    },
    {
      "parentId": 1,
      "childId": 2
    },
    {
      "parentId": 1,
      "childId": 3
    }
  ],
  "sampleCount": 1
}
```

TestSpec D166 (ONCO-PHYLO-001 M1): cluster 1 is the trunk under the germline root and carries both subclones, since 0.6 + 0.3 <= 1.0 satisfies the sum rule. The root id is one below the smallest cluster id, capped at -1. The LICHeE diagnostics are returned as well; see [reconstruct_phylogeny_from_cluster_summaries](reconstruct_phylogeny_from_cluster_summaries.md) for a worked example of those.

## Performance

- **Time Complexity:** exponential in the worst case; bounded by the LICHeE grow-call budget
- **Space Complexity:** O(k^2)

## References

- Popic, V. et al. (2015). Fast and scalable inference of multi-sample cancer lineages (LICHeE). *Genome Biology* 16:91.

## See Also

- [reconstruct_phylogeny_from_cluster_summaries](reconstruct_phylogeny_from_cluster_summaries.md)
- [identify_trunk_mutations](identify_trunk_mutations.md)
- [identify_branch_mutations](identify_branch_mutations.md)
