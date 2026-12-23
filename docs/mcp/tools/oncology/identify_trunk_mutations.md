# identify_trunk_mutations

The clusters on the trunk of a clonal phylogeny (present in every tumour cell).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `identify_trunk_mutations` |
| **Title** | Oncology — Identify Trunk Mutations |
| **Method ID** | `OncologyAnalyzer.IdentifyTrunkMutations` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IdentifyTrunkMutations` |
| **Backing unit** | ONCO-PHYLO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Walks the tree from the germline root down the single-child path and returns the ids of the clusters it passes, stopping at the first cluster with more than one child. Those clusters are the truncal mutations: every tumour cell in every sample carries them.

The phylogeny is supplied as data, so the result of `reconstruct_phylogeny` can be round-tripped straight into this tool (Evidence rule 6).

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.IdentifyTrunkMutations`)
- Library member: [OncologyAnalyzer.PhylogenyHeterogeneity.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs) (`OncologyAnalyzer.IdentifyTrunkMutations`)
- Algorithm doc: [Tumor_Phylogeny_Reconstruction.md](../../../algorithms/Oncology/Tumor_Phylogeny_Reconstruction.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-PHYLO-001-Evidence.md](../../../Evidence/ONCO-PHYLO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S132 / D132 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `phylogeny` | object | Yes | A clonal phylogeny, e.g. the result of reconstruct_phylogeny. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `clusterIds` | array | Ids of the trunk clusters, from the root downwards. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The phylogeny is missing, a cluster id repeats, or an edge names a cluster the tree does not hold. |
| 1001 | A cancer cell fraction is outside [0, 1], or the clusters do not all carry the same number of samples. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: One truncal cluster above two branches

**User Prompt:**
> Which clusters are truncal in this two-sample tree?

**Expected Tool Call:**

```json
{
  "tool": "identify_trunk_mutations",
  "arguments": {
    "phylogeny": {
      "rootId": 0,
      "clusters": [
        {
          "id": 1,
          "ccfPerSample": [
            1.0,
            1.0
          ]
        },
        {
          "id": 2,
          "ccfPerSample": [
            0.6,
            0.0
          ]
        },
        {
          "id": 3,
          "ccfPerSample": [
            0.0,
            0.7
          ]
        }
      ],
      "edges": [
        {
          "parentId": 0,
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
      "sampleCount": 2
    }
  }
}
```

**Response:**

```json
{
  "clusterIds": [
    1
  ]
}
```

TestSpec D132 (ONCO-PHYLO-001 M6): cluster 1 is the only cluster above the split, so it is the trunk; 2 and 3 are the private branches of the two samples.

## Performance

- **Time Complexity:** O(k)
- **Space Complexity:** O(k)

## References

- Popic, V. et al. (2015). Fast and scalable inference of multi-sample cancer lineages (LICHeE). *Genome Biology* 16:91.
- Gerlinger, M. et al. (2012). Intratumor heterogeneity and branched evolution revealed by multiregion sequencing. *New England Journal of Medicine* 366(10):883-892.

## See Also

- [identify_branch_mutations](identify_branch_mutations.md)
- [reconstruct_phylogeny](reconstruct_phylogeny.md)
