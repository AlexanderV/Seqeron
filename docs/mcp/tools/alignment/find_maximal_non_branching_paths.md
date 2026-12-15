# find_maximal_non_branching_paths

Maximal non-branching paths of a directed graph (Compeau & Pevzner MaximalNonBranchingPaths, Rosalind BA3M): every path whose inner nodes have in-degree 1 and out-degree 1 and that starts and ends at a node that does not (a 1-in-1-out node can only be inner), plus every isolated cycle of 1-in-1-out nodes (reported starting and ending at its ordinally smallest node). Parallel edges are separate paths; every edge lies on exactly one path. Start nodes are taken in ordinal order, their edges in the stored order, followed by the isolated cycles. Each path is a node list of at least two nodes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `find_maximal_non_branching_paths` |
| **Method ID** | `SequenceAssembler.FindMaximalNonBranchingPaths` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Maximal non-branching paths of a directed graph (Compeau & Pevzner MaximalNonBranchingPaths, Rosalind BA3M): every path whose inner nodes have in-degree 1 and out-degree 1 and that starts and ends at a node that does not (a 1-in-1-out node can only be inner), plus every isolated cycle of 1-in-1-out nodes (reported starting and ending at its ordinally smallest node). Parallel edges are separate paths; every edge lies on exactly one path. Start nodes are taken in ordinal order, their edges in the stored order, followed by the isolated cycles. Each path is a node list of at least two nodes.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1182](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1182)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `graph` | array<object> | Yes | Out-adjacency list {node, successors[]} (e.g. from build_de_bruijn_graph); nodes that appear only as successors are included automatically; a node may be listed once. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `paths` | array<array<string>> | Paths as node lists (at least two nodes each): the non-1-in-1-out start nodes in ordinal order with their edges in stored order, then the isolated cycles. |

## Errors

| Code | Message |
|------|---------|
| 4001 | graph is null, a node has no name, or a node is listed twice |

## Examples

### Example 1: Rosalind BA3M sample

**Tool Call:**
```json
{
  "tool": "find_maximal_non_branching_paths",
  "arguments": {
    "graph": [
      {
        "node": "1",
        "successors": [
          "2"
        ]
      },
      {
        "node": "2",
        "successors": [
          "3"
        ]
      },
      {
        "node": "3",
        "successors": [
          "4",
          "5"
        ]
      },
      {
        "node": "6",
        "successors": [
          "7"
        ]
      },
      {
        "node": "7",
        "successors": [
          "6"
        ]
      }
    ]
  }
}
```

**Response:**
```json
{
  "paths": [
    [
      "1",
      "2",
      "3"
    ],
    [
      "3",
      "4"
    ],
    [
      "3",
      "5"
    ],
    [
      "6",
      "7",
      "6"
    ]
  ]
}
```

## References

- Compeau & Pevzner, MaximalNonBranchingPaths (Rosalind BA3M); contigs of a de Bruijn graph of k-mers: BA3K.
- [build_de_bruijn_graph](build_de_bruijn_graph.md)
