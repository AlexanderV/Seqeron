# transitive_reduce_string_graph

Myers' (2005) transitive edge reduction of a string graph (Algorithm 1 as implemented by SGA SGTransitiveReductionVisitor): for every node v with out-edges sorted by overhang (ties by target), an edge v -> x is removed when a path v -> w -> x exists with len(v,w) + len(w,x) <= longest(v) + fuzz (stage 1), or when w -> x is the shortest edge of w or shorter than fuzz (stage 2). Decisions use the original graph; with doubleStranded the twin edge (to^1 -> from^1; node id = read*2 + orientation) is removed with it. Returns the remaining edges in input order.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `transitive_reduce_string_graph` |
| **Method ID** | `SequenceAssembler.TransitiveReduceStringGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Myers' (2005) transitive edge reduction of a string graph (Algorithm 1 as implemented by SGA SGTransitiveReductionVisitor): for every node v with out-edges sorted by overhang (ties by target), an edge v -> x is removed when a path v -> w -> x exists with len(v,w) + len(w,x) <= longest(v) + fuzz (stage 1), or when w -> x is the shortest edge of w or shorter than fuzz (stage 2). Decisions use the original graph; with doubleStranded the twin edge (to^1 -> from^1; node id = read*2 + orientation) is removed with it. Returns the remaining edges in input order.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L101](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L101)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `edges` | array | Yes | Dovetail edges {from, to, overhang, overlap}: a suffix of node `from` overlaps a prefix of node `to`; overhang = bases of `to` not covered by the overlap. |
| `nodeCount` | integer | Yes | Number of nodes; edge endpoints must lie in [0, nodeCount). |
| `fuzz` | integer | No | Fuzz of the reduction (SGA FUZZ = 10), >= 0. (default: 10) |
| `doubleStranded` | boolean | No | Edges come with their twins (node u's twin is u ^ 1); the twin of a removed edge is removed too. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `edges` | array | see the tool description |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- Myers 2005 Algorithm 1; SGA `SGTransitiveReductionVisitor`; oracle `tools/review/oracles/B10/string_graph_oracle.py`.
