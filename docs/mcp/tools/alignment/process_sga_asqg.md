# process_sga_asqg

Reads ASQG text as SGUtil::loadASQG does (jts/sga master SGUtil.cpp, SQG/ASQG.cpp, SQG.h): lines HT (header tags OL minimum overlap, ER error rate, CN containment, TE transitive; no TE tag = transitive edges assumed, with SGA's warning), VT id sequence [SS:i:1] and ED followed by the overlap 'id1 id2 start1 end1 length1 start2 end2 length2 isReverse numDiffs' as one tab field; an unknown or too short record, a header after a vertex, a vertex after an edge, an edge before any vertex, an incomplete record or a malformed tag aborts SGA and is an error here. The graph is then processed as process_sga_string_graph does (twin edges, super repeats above maxEdges, SGDuplicateVisitor, optional SGIdenticalRemoveVisitor, SGContainRemoveVisitor rounds with remodelling) and written as Bigraph::writeASQG does: header 'HT VN:i:1 ER:f: OL:i: CN:i: TE:i:' (C++ float output, 6 significant digits), VT records in id order, ED records per vertex in adjacency order, canonical direction only (id1 <= id2), a containment once, numDiffs -1. resolveSmallRepeatLength > 0 adds sga assemble's --resolve-small step (SGSmallRepeatResolveVisitor: the shortest edge X->Y of a vertex with 2-10 edges in a direction is deleted with its twin when Y has a longer edge in the twin's direction and both length gaps exceed the value; repeated until nothing changes).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `process_sga_asqg` |
| **Method ID** | `SequenceAssembler.ProcessSgaAsqg` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Reads ASQG text as SGUtil::loadASQG does (jts/sga master SGUtil.cpp, SQG/ASQG.cpp, SQG.h): lines HT (header tags OL minimum overlap, ER error rate, CN containment, TE transitive; no TE tag = transitive edges assumed, with SGA's warning), VT id sequence [SS:i:1] and ED followed by the overlap 'id1 id2 start1 end1 length1 start2 end2 length2 isReverse numDiffs' as one tab field; an unknown or too short record, a header after a vertex, a vertex after an edge, an edge before any vertex, an incomplete record or a malformed tag aborts SGA and is an error here. The graph is then processed as process_sga_string_graph does (twin edges, super repeats above maxEdges, SGDuplicateVisitor, optional SGIdenticalRemoveVisitor, SGContainRemoveVisitor rounds with remodelling) and written as Bigraph::writeASQG does: header 'HT VN:i:1 ER:f: OL:i: CN:i: TE:i:' (C++ float output, 6 significant digits), VT records in id order, ED records per vertex in adjacency order, canonical direction only (id1 <= id2), a containment once, numDiffs -1. resolveSmallRepeatLength > 0 adds sga assemble's --resolve-small step (SGSmallRepeatResolveVisitor: the shortest edge X->Y of a vertex with 2-10 edges in a direction is deleted with its twin when Y has a longer edge in the twin's direction and both length gaps exceed the value; repeated until nothing changes).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Asqg.cs#L151](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Asqg.cs#L151)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `asqg` | string | No | ASQG file text (tab-separated records). (default: ) |
| `minOverlap` | integer | No | loadASQG -m: overlaps with a smaller match are not loaded (default 0). (default: 0) |
| `maxEdges` | integer | No | --max-edges (default 128): super-repeat threshold. (default: 128) |
| `exactMode` | boolean | No | sga assemble --exact: no remodelling. (default: false) |
| `removeIdentical` | boolean | No | Run SGIdenticalRemoveVisitor first (default false). (default: false) |
| `removeContained` | boolean | No | Run the SGContainRemoveVisitor rounds (default true). (default: true) |
| `resolveSmallRepeatLength` | integer | No | sga assemble --resolve-small: when positive, SGSmallRepeatResolveVisitor(minDiff = this value) runs repeatedly after the containment rounds on length-sorted adjacency lists (default 0 = off). (default: 0) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `graph` | object | The processed graph as `process_sga_string_graph` returns it (vertices with adjacency lists, containment flag, rounds, removal counts). |
| `asqg` | string | The graph as `Bigraph::writeASQG` writes it. |
| `warnings` | array | The loader warnings (no `TE` tag). |

## Errors

| Code | Message |
|------|---------|
| 4001 | Empty or malformed ASQG text (unknown or short record, misplaced record, incomplete record, bad tag or overlap) |

## References

- [SequenceAssembler.ProcessSgaAsqg](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Asqg.cs#L151)
- Sources: jts/sga master `src/StringGraph/SGUtil.cpp`, `src/SQG/ASQG.cpp`, `src/SQG/SQG.h`, `src/Bigraph/Bigraph.cpp` (`writeASQG`), `src/Bigraph/Edge.cpp`, `src/Util/Match.cpp`; oracle `tools/review/oracles/B10/sga_asqg_oracle.py` (130 graphs, 11 rejected files).
