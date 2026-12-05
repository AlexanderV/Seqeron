# build_de_bruijn_graph

The textbook de Bruijn graph of the reads (Compeau & Pevzner; Langmead): one edge per k-mer of every read from its (k-1)-mer prefix to its (k-1)-mer suffix, multiedges kept (a repeated k-mer adds a repeated successor), single strand. Returns the out-adjacency list; feed it to find_maximal_non_branching_paths. (assemble_de_bruijn builds its own graph with the Velvet double-strand rules and cleaning.)

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `build_de_bruijn_graph` |
| **Method ID** | `SequenceAssembler.BuildDeBruijnGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The textbook de Bruijn graph of the reads (Compeau & Pevzner; Langmead): one edge per k-mer of every read from its (k-1)-mer prefix to its (k-1)-mer suffix, multiedges kept (a repeated k-mer adds a repeated successor), single strand. Returns the out-adjacency list; feed it to find_maximal_non_branching_paths. (assemble_de_bruijn builds its own graph with the Velvet double-strand rules and cleaning.)

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1107](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1107)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input sequence reads. |
| `k` | integer | Yes | k-mer length k (>= 2); nodes are (k-1)-mers. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `graph` | array<object> | Out-adjacency list `{node, successors[]}`: one edge per k-mer of every read from its (k-1)-mer prefix to its (k-1)-mer suffix; a repeated k-mer is a repeated successor. |

## Errors

| Code | Message |
|------|---------|
| 4001 | reads is null |
| 4002 | k < 2 |

## Examples

### Example 1: AAABBBA, k = 3 (Langmead)

**Tool Call:**
```json
{
  "tool": "build_de_bruijn_graph",
  "arguments": {
    "reads": [
      "AAABBBA"
    ],
    "k": 3
  }
}
```

**Response:**
```json
{
  "graph": [
    {
      "node": "AA",
      "successors": [
        "AA",
        "AB"
      ]
    },
    {
      "node": "AB",
      "successors": [
        "BB"
      ]
    },
    {
      "node": "BB",
      "successors": [
        "BB",
        "BA"
      ]
    }
  ]
}
```

## References

- Compeau & Pevzner, Bioinformatics Algorithms ch. 3 (Rosalind BA3K); Langmead, De Bruijn Graph assembly (JHU notes) p.5-11.
- [find_maximal_non_branching_paths](find_maximal_non_branching_paths.md)
- [assemble_de_bruijn](assemble_de_bruijn.md)
