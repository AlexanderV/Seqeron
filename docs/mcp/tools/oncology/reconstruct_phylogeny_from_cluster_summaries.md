# reconstruct_phylogeny_from_cluster_summaries

LICHeE lineage tree from cluster summaries, with standard errors and robustness filtering.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `reconstruct_phylogeny_from_cluster_summaries` |
| **Title** | Oncology — Reconstruct Phylogeny from Cluster Summaries |
| **Method ID** | `OncologyAnalyzer.ReconstructPhylogeny` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.ReconstructPhylogenyFromClusterSummaries` |
| **Backing unit** | ONCO-PHYLO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The summary-driven form of `reconstruct_phylogeny`. Each cluster carries its per-sample standard deviation and member count, so the sum rule is tested against the standard error of the mean rather than the raw margin alone, and LICHeE's robustness filter can drop clusters that too few samples support before the search starts.

The diagnostics tell the caller how the tree was found: `errorScore` is the LICHeE error of the chosen tree, `validTreeCount` how many spanning trees satisfied the rule, `usedCompleteNetwork` whether the search had to fall back to the complete constraint network (LICHeE `ALL_EDGES`), and `removedClusterIds` which clusters the robustness filter removed.

A lower tolerance can change which tree is chosen, as the second example shows.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.ReconstructPhylogenyFromClusterSummaries`)
- Library member: [OncologyAnalyzer.PhylogenyHeterogeneity.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs) (`OncologyAnalyzer.ReconstructPhylogeny`)
- Algorithm doc: [Tumor_Phylogeny_Reconstruction.md](../../../algorithms/Oncology/Tumor_Phylogeny_Reconstruction.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-PHYLO-001-Evidence.md](../../../Evidence/ONCO-PHYLO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S166 / D166 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `clusters` | array | Yes | The cluster summaries: a distinct id, one centroid and one standard deviation per sample, and the member count. |
| `tolerance` | number | No | LICHeE error margin on the sum rule (>= 0); library default 0.1. |
| `removeNonRobustClusters` | boolean | No | true drops the clusters without robust support before the search (LICHeE default); library default true. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `rootId` | integer | Id of the synthetic germline root. |
| `clusters` | array | The clusters of the tree. |
| `edges` | array | The parent-to-child edges of the tree. |
| `sampleCount` | integer | Samples each cluster carries a CCF for. |
| `tolerance` | number | The error margin the tree was built with. |
| `errorScore` | number | LICHeE error score of the chosen tree. |
| `validTreeCount` | integer | Valid spanning trees the search found. |
| `usedCompleteNetwork` | boolean | Whether the complete-constraint-network fallback was used. |
| `removedClusterIds` | array | Ids of the clusters dropped as not robust. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The tolerance is negative, a cluster id repeats, or the summaries do not all carry the same number of samples. |
| 1001 | A member count is below 1, or a standard deviation is negative. |
| 1002 | No lineage tree satisfies the sum rule (LICHeE Eq. 5) for these CCF clusters at the given tolerance; increase the tolerance or re-cluster the CCFs. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: LICHeE T2 patient (default tolerance 0.1)

**User Prompt:**
> Reconstruct the lineage tree from these three cluster summaries.

**Expected Tool Call:**

```json
{
  "tool": "reconstruct_phylogeny_from_cluster_summaries",
  "arguments": {
    "clusters": [
      {
        "id": 1,
        "ccfPerSample": [
          0.3748,
          0.0
        ],
        "stdDevPerSample": [
          0.09695854784391114,
          0.0
        ],
        "memberCount": 5
      },
      {
        "id": 2,
        "ccfPerSample": [
          0.5379999999999999,
          0.44599999999999995
        ],
        "stdDevPerSample": [
          0.02654555832275271,
          0.01920069443188622
        ],
        "memberCount": 3
      },
      {
        "id": 3,
        "ccfPerSample": [
          0.0,
          0.46199999999999997
        ],
        "stdDevPerSample": [
          0.0,
          0.053
        ],
        "memberCount": 2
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
        0.3748,
        0.0
      ]
    },
    {
      "id": 2,
      "ccfPerSample": [
        0.5379999999999999,
        0.44599999999999995
      ]
    },
    {
      "id": 3,
      "ccfPerSample": [
        0.0,
        0.46199999999999997
      ]
    }
  ],
  "edges": [
    {
      "parentId": -1,
      "childId": 2
    },
    {
      "parentId": 2,
      "childId": 1
    },
    {
      "parentId": 2,
      "childId": 3
    }
  ],
  "sampleCount": 2,
  "tolerance": 0.1,
  "errorScore": 0.016000000000000014,
  "validTreeCount": 1,
  "usedCompleteNetwork": false,
  "removedClusterIds": []
}
```

TestSpec D166 (ONCO-PHYLO-001 T02150): cluster 2 is the parent of both others and the single valid tree carries an error score of 0.016.

### Example 2: The same summaries at tolerance 0

**Expected Tool Call:**

```json
{
  "tool": "reconstruct_phylogeny_from_cluster_summaries",
  "arguments": {
    "clusters": [
      {
        "id": 1,
        "ccfPerSample": [
          0.3748,
          0.0
        ],
        "stdDevPerSample": [
          0.09695854784391114,
          0.0
        ],
        "memberCount": 5
      },
      {
        "id": 2,
        "ccfPerSample": [
          0.5379999999999999,
          0.44599999999999995
        ],
        "stdDevPerSample": [
          0.02654555832275271,
          0.01920069443188622
        ],
        "memberCount": 3
      },
      {
        "id": 3,
        "ccfPerSample": [
          0.0,
          0.46199999999999997
        ],
        "stdDevPerSample": [
          0.0,
          0.053
        ],
        "memberCount": 2
      }
    ],
    "tolerance": 0.0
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
        0.3748,
        0.0
      ]
    },
    {
      "id": 2,
      "ccfPerSample": [
        0.5379999999999999,
        0.44599999999999995
      ]
    },
    {
      "id": 3,
      "ccfPerSample": [
        0.0,
        0.46199999999999997
      ]
    }
  ],
  "edges": [
    {
      "parentId": -1,
      "childId": 1
    },
    {
      "parentId": -1,
      "childId": 2
    },
    {
      "parentId": -1,
      "childId": 3
    }
  ],
  "sampleCount": 2,
  "tolerance": 0.0,
  "errorScore": 0.0,
  "validTreeCount": 2,
  "usedCompleteNetwork": true,
  "removedClusterIds": []
}
```

TestSpec D166 (ONCO-PHYLO-001 T02150, tolerance 0): with no margin the restricted network has no valid tree, so LICHeE falls back to the complete network, finds two trees of error score 0 and attaches all three clusters directly to the germline root.

## Performance

- **Time Complexity:** exponential in the worst case; bounded by the LICHeE grow-call budget
- **Space Complexity:** O(k^2)

## References

- Popic, V. et al. (2015). Fast and scalable inference of multi-sample cancer lineages (LICHeE). *Genome Biology* 16:91.

## See Also

- [reconstruct_phylogeny](reconstruct_phylogeny.md)
- [summarize_ccf_cluster](summarize_ccf_cluster.md)
