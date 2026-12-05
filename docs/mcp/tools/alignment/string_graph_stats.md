# string_graph_stats

SGA SGGraphStatsVisitor on an explicit string graph: vertices (reads), edges (sense + antisense edge entries, a twin pair counts twice), islands (no edge), tips (edges on one side only), monobranch / dibranch vertices (more than one edge on one / both sides), simple vertices (exactly one edge on a side) and the sum of the edge lengths; summary is SGA's printf line. Node 2r / 2r+1 = read r forward / reverse complement when doubleStranded (sense edges leave the forward node, antisense edges the reverse node).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `string_graph_stats` |
| **Method ID** | `SequenceAssembler.GetStringGraphStats` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

SGA SGGraphStatsVisitor on an explicit string graph: vertices (reads), edges (sense + antisense edge entries, a twin pair counts twice), islands (no edge), tips (edges on one side only), monobranch / dibranch vertices (more than one edge on one / both sides), simple vertices (exactly one edge on a side) and the sum of the edge lengths; summary is SGA's printf line. Node 2r / 2r+1 = read r forward / reverse complement when doubleStranded (sense edges leave the forward node, antisense edges the reverse node).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraphVisitors.cs#L51](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraphVisitors.cs#L51)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `nodeCount` | integer | Yes | Number of oriented nodes (2 per read when doubleStranded). |
| `edges` | array | Yes | Dovetail edges {from, to, overhang, overlap}. |
| `doubleStranded` | boolean | No | Two oriented nodes per read (default true). (default: true) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `vertices` | integer | Vertices (reads). |
| `edges` | integer | Sense + antisense edge entries. |
| `islands` | integer | Vertices with no edge. |
| `tips` | integer | Vertices with edges on one side only. |
| `monobranch` | integer | Vertices with more than one edge on one side only. |
| `dibranch` | integer | Vertices with more than one edge on both sides. |
| `simple` | integer | Vertices with exactly one edge on a side. |
| `sumEdgeLength` | integer | Sum of the edge lengths (overhangs). |
| `summary` | string | SGA's printf line. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- SGA `SGGraphStatsVisitor` (`SGVisitors.cpp`); oracle `tools/review/oracles/B10/sga_visitors_oracle.py`.
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
