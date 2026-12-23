# identify_branch_mutations

The clusters off the trunk of a clonal phylogeny (subclonal branches).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `identify_branch_mutations` |
| **Title** | Oncology — Identify Branch Mutations |
| **Method ID** | `OncologyAnalyzer.IdentifyBranchMutations` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.IdentifyBranchMutations` |
| **Backing unit** | ONCO-PHYLO-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

The complement of `identify_trunk_mutations` within the same tree: every cluster that is not on the unbranched path from the root. These are the subclonal mutations, carried by part of the tumour only, and in a multi-region tree they are typically the region-private clusters.

## Core Documentation Reference

- MCP binding: [OncologyTools.Clonality.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.Clonality.cs) (`OncologyTools.IdentifyBranchMutations`)
- Library member: [OncologyAnalyzer.PhylogenyHeterogeneity.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.PhylogenyHeterogeneity.cs) (`OncologyAnalyzer.IdentifyBranchMutations`)
- Algorithm doc: [Tumor_Phylogeny_Reconstruction.md](../../../algorithms/Oncology/Tumor_Phylogeny_Reconstruction.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-PHYLO-001-Evidence.md](../../../Evidence/ONCO-PHYLO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S130 / D130 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `phylogeny` | object | Yes | A clonal phylogeny, e.g. the result of reconstruct_phylogeny. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `clusterIds` | array | Ids of the branch clusters. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The phylogeny is missing, a cluster id repeats, or an edge names a cluster the tree does not hold. |
| 1001 | A cancer cell fraction is outside [0, 1], or the clusters do not all carry the same number of samples. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Two private branches below the trunk

**Expected Tool Call:**

```json
{
  "tool": "identify_branch_mutations",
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
    2,
    3
  ]
}
```

TestSpec D130 (ONCO-PHYLO-001 M7): the complement of the trunk [1] in the same tree.

## Performance

- **Time Complexity:** O(k)
- **Space Complexity:** O(k)

## References

- Werner, B. et al. (2017). Reconstructing the in vivo dynamics of hematopoietic stem cells from telomere length distributions. *Nature Communications* 8:14973.
- Popic, V. et al. (2015). Fast and scalable inference of multi-sample cancer lineages (LICHeE). *Genome Biology* 16:91.

## See Also

- [identify_trunk_mutations](identify_trunk_mutations.md)
- [reconstruct_phylogeny](reconstruct_phylogeny.md)
