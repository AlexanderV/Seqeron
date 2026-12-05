# process_sga_string_graph

Loads an SGA string graph from ASQG records (vertices with sequences, overlaps with match intervals) as SGUtil::loadASQG does (twin edge pairs, containment edges, super repeats above maxEdges, SGDuplicateVisitor) and runs SGA's containment visitors (jts/sga master SGVisitors.cpp, SGAlgorithms.cpp, StringGraph/RemovalAlgorithm.cpp): removeIdentical = SGIdenticalRemoveVisitor (a contained vertex with an identical-sequence containment neighbour is deleted without remodelling); removeContained = while (hasContainment) SGContainRemoveVisitor: for each contained vertex, unless the graph has transitive edges (hasTransitive) or is in exact mode, the edges the neighbours need once the vertex is gone are added first (remodelVertexForExcision: computeRequiredOverlaps = findPotentialOverlaps through the deleted vertex's edges with the error rate checked on the sequences + eliminateReachableEdges with isOverlapTransitive/inferTransitiveOverlap, shortest edge first), then the vertex and its edges are deleted. errorRate is rounded to single precision as SGA stores it. Vertices are visited in ascending id order (SGA: hash order). Returns the remaining vertices with their adjacency lists in SGA order.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `process_sga_string_graph` |
| **Method ID** | `SequenceAssembler.ProcessSgaStringGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Loads an SGA string graph from ASQG records (vertices with sequences, overlaps with match intervals) as SGUtil::loadASQG does (twin edge pairs, containment edges, super repeats above maxEdges, SGDuplicateVisitor) and runs SGA's containment visitors (jts/sga master SGVisitors.cpp, SGAlgorithms.cpp, StringGraph/RemovalAlgorithm.cpp): removeIdentical = SGIdenticalRemoveVisitor (a contained vertex with an identical-sequence containment neighbour is deleted without remodelling); removeContained = while (hasContainment) SGContainRemoveVisitor: for each contained vertex, unless the graph has transitive edges (hasTransitive) or is in exact mode, the edges the neighbours need once the vertex is gone are added first (remodelVertexForExcision: computeRequiredOverlaps = findPotentialOverlaps through the deleted vertex's edges with the error rate checked on the sequences + eliminateReachableEdges with isOverlapTransitive/inferTransitiveOverlap, shortest edge first), then the vertex and its edges are deleted. errorRate is rounded to single precision as SGA stores it. Vertices are visited in ascending id order (SGA: hash order). Returns the remaining vertices with their adjacency lists in SGA order.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraphRemodel.cs#L82](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraphRemodel.cs#L82)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `vertices` | array | Yes | Vertices {id, sequence, substringContained} (unique ids). |
| `overlaps` | array | Yes | Overlaps {id1, id2, start1, end1, length1, start2, end2, length2, isReverse, numDiffs} in file order (match intervals inclusive, 0-based). |
| `errorRate` | number | No | ASQG header ER: error rate (single-precision rounded). (default: 0) |
| `minOverlap` | integer | No | ASQG header OL: minimum overlap used when remodelling. (default: 0) |
| `hasTransitive` | boolean | No | ASQG header HT: the overlap set still holds transitive edges (no remodelling). (default: false) |
| `exactMode` | boolean | No | sga assemble --exact: no remodelling. (default: false) |
| `loadMinOverlap` | integer | No | loadASQG -m: overlaps with a smaller match are not loaded. (default: 0) |
| `maxEdges` | integer | No | --max-edges (default 128): super-repeat threshold. |
| `removeIdentical` | boolean | No | Run SGIdenticalRemoveVisitor first (default false). |
| `removeContained` | boolean | No | Run the SGContainRemoveVisitor rounds (default true). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `vertices` | array | Remaining vertices {id, contained, edges[{to, antisense, reverseComplement, matchStart, matchEnd, seqLength}]} in ascending id order, edges in SGA adjacency order. |
| `hasContainment` | boolean | The graph's containment flag at the end. |
| `containRounds` | integer | Rounds of SGContainRemoveVisitor. |
| `identicalRemoved` | integer | Vertices removed by SGIdenticalRemoveVisitor. |
| `containedRemoved` | integer | Vertices removed by SGContainRemoveVisitor. |
| `duplicateEdgesRemoved` | integer | Edges removed by SGDuplicateVisitor at load. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null vertices or overlaps, duplicate vertex ids, an invalid match coordinate); the message names the parameter |

## References

- SGA `SGVisitors.cpp` (`SGContainRemoveVisitor`, `SGIdenticalRemoveVisitor`, `SGDuplicateVisitor`), `SGAlgorithms.cpp` (`remodelVertexForExcision`, `inferTransitiveOverlap`, `isOverlapTransitive`), `StringGraph/RemovalAlgorithm.cpp`; oracle `tools/review/oracles/B10/sga_remodel_oracle.py` (150 graphs).
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
