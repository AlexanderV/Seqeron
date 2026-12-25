# clean_string_graph

The graph clean-up of SGA assemble on an already transitively reduced string graph, in SGA order: edge cap (--max-edges, super repeats), tip trimming (SGTrimVisitor, minTipLength / tipRounds), small-repeat resolution (SGSmallRepeatResolveVisitor), and variation smoothing (SGSmoothingVisitor with the SGSearch breadth-first walk search, bubbleRounds). Input: the sequence of every oriented node (node 2r / 2r+1 = read r forward / reverse complement when doubleStranded), the dovetail edges, and per-read coverage. Returns per-read removal flags, the remaining edges and the counts of super-repeat reads, tip reads, small-repeat edges, bubbles (complex = more than two branches) and bubble reads. Defaults are SGA's (see assemble_string_graph).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `clean_string_graph` |
| **Method ID** | `SequenceAssembler.CleanStringGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The graph clean-up of SGA assemble on an already transitively reduced string graph, in SGA order: edge cap (--max-edges, super repeats), tip trimming (SGTrimVisitor, minTipLength / tipRounds), small-repeat resolution (SGSmallRepeatResolveVisitor), and variation smoothing (SGSmoothingVisitor with the SGSearch breadth-first walk search, bubbleRounds). Input: the sequence of every oriented node (node 2r / 2r+1 = read r forward / reverse complement when doubleStranded), the dovetail edges, and per-read coverage. Returns per-read removal flags, the remaining edges and the counts of super-repeat reads, tip reads, small-repeat edges, bubbles (complex = more than two branches) and bubble reads. Defaults are SGA's (see assemble_string_graph).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraphCleanup.cs#L84](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraphCleanup.cs#L84)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `nodeSequences` | array | Yes | Sequence of every oriented node. |
| `edges` | array | Yes | Dovetail edges {from, to, overhang, overlap} (with their twins when doubleStranded). |
| `coverage` | array | Yes | Coverage of every read (>= 1); one entry per read (nodes / strand count). |
| `doubleStranded` | boolean | No | Two oriented nodes per read (bidirected graph). (default: true) |
| `minTipLength` | integer | No | Remove dead-end unitigs shorter than this many bases (SGA -l; default 300); 0 = no tip removal. (default: 300) |
| `tipRounds` | integer | No | Maximum tip-removal rounds (SGA -x, default 10). (default: 10) |
| `bubbleRounds` | integer | No | Bubble-removal rounds (SGA -b, default 3); 0 = keep every bubble. (default: 3) |
| `maxBubbleDivergence` | number | No | Maximum divergence of a removed bubble branch (SGA -d, default 0.05). (default: 0.05) |
| `maxBubbleGapDivergence` | number | No | Maximum gap divergence (SGA -g, default 0.01). (default: 0.01) |
| `maxBubbleIndelLength` | integer | No | Maximum indel length (SGA --max-indel, default 20). (default: 20) |
| `cumulativeIndelLength` | boolean | No | true (default, SGA): cumulative indel length; false = longest single indel run. (default: true) |
| `maxBubbleWalks` | integer | No | Most branches of a bubble (SGA MAX_WALKS, default 10). (default: 10) |
| `maxBubbleDistance` | integer | No | Longest bubble walk in bases (SGA MAX_DISTANCE, default 5000). (default: 5000) |
| `smallRepeatResolveLength` | integer | No | Small-repeat resolution length (SGA -r); 0 (default) = off. (default: 0) |
| `maxEdges` | integer | No | Edge cap per read (SGA --max-edges, default 128). (default: 128) |
| `fuzz` | integer | No | Fuzz carried in the options (SGA FUZZ = 10; the clean-up itself does not reduce edges). (default: 10) |
| `removeDuplicateEdges` | boolean | No | SGA SGDuplicateVisitor (default true): keep only the shortest of several edges of a vertex in one direction to the same neighbour vertex. (default: true) |
| `containedReads` | array | No | SGA SGContainRemoveVisitor (exact mode): per read, true = the read is contained in another; it is removed with all its edges before the clean-up. Omit when contained reads are already gone. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `removedReads` | array | see the tool description |
| `edges` | array | see the tool description |
| `superRepeatReads` | integer | see the tool description |
| `tipReads` | integer | see the tool description |
| `smallRepeatEdges` | integer | see the tool description |
| `bubbles` | integer | see the tool description |
| `complexBubbles` | integer | see the tool description |
| `bubbleReads` | integer | see the tool description |
| `duplicateEdges` | integer | see the tool description |
| `inputStats` | string | SGA SGGraphStatsVisitor line of the input graph |
| `finalStats` | string | SGA SGGraphStatsVisitor line of the final compacted graph |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- SGA `assemble` (`SGTrimVisitor`, `SGSmoothingVisitor`, `SGSmallRepeatResolveVisitor`, `SGSuperRepeatVisitor`); oracle `tools/review/oracles/B10/string_graph_oracle.py`.
