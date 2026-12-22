# abyss_path_overlap

ABySS 2.3.7 PathOverlap on a contig adjacency graph (ADJ) and a path file: finds paths that overlap by whole contigs and adds them to the graph (overlap), assembles unambiguously overlapping paths (assemble, --SS) or trims the overlapping contigs from the path ends (trim); paths, repeat contigs and the `-g` graph equal the real binary on 960 generated cases.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_path_overlap` |
| **Method ID** | `SequenceAssembler.AbyssPathOverlap` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of the path logic of `PathOverlap` (`PathOverlap.cpp`, `ContigGraphAlgorithms.h`, `ContigGraph.h`, `AdjIO.h` of ABySS 2.3.7). A path overlaps another when a suffix of it (a stretch of whole contig nodes, read in either orientation) equals a prefix of the other. `mode = overlap`: the paths become graph vertices (summed length and coverage) with edges for every overlap (distance = minus the overlap length in bases); only the graph is written, no paths (`--overlap` clears the paths before the output). `mode = assemble`: path vertices are merged into the graph, an edge is assembled when its source has one out edge, its target one in edge, it is not a palindrome and the two path vertices overlap (`strandSpecific`: only edges between two forward vertices); merged paths are named one past the numeric id of the last input path and the merged inputs are dropped. `mode = trim`: every path loses the largest overlap at each end (repeated until no overlap remains), ambiguous end nodes are removed, single-contig paths are dropped, and the removed contigs are returned in `repeatContigs`. A path line with an id only removes that contig from the graph. A path whose consecutive nodes are not graph edges aborts the real binary (`no edge`); here an `ArgumentException`.

`graph` is the ADJ graph `-g` writes (an edge whose distance is the default `-(k-1)` is written without `[d=...]`).

Verified against apt abyss 2.3.7 on 960 generated graph / path-file pairs: 240 `overlap`, 240 `assemble` (140 with merged paths), 240 `assemble --SS` (92 with merged paths), 240 `trim` (239 with removed contigs): written paths, `-r` repeat contigs and the `-g` graph equal (R20c, F1940).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPathOverlap.cs#L48](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPathOverlap.cs#L48)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.14)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `adj` | string | Yes | Contig adjacency graph in ADJ format (one line per contig: 'name length coverage TAB ; out edges of + TAB ; in edges'). |
| `paths` | string | Yes | Path file text: one 'id TAB node node ...' line per path. |
| `mode` | string | No | 'overlap' (default), 'assemble' or 'trim'. |
| `strandSpecific` | boolean | No | --SS: strand-specific, only edges between forward vertices are assembled. (default: false) |
| `k` | integer | No | -k k-mer size (default 25): the default edge distance is -(k-1); a gap node nN counts n + k - 1 bases. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `paths` | array<object> | Written paths `{id, path}` in output order. |
| `repeatContigs` | array<string> | Contigs removed by `trim` (the `-r` file), sorted by contig index. |
| `overlapRounds` | integer | Number of `Found N overlaps` rounds of `trim`. |
| `graph` | string | The graph `-g` writes, ADJ format. |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException: null input, unknown mode, not an ADJ file, unknown contig name, or a path whose consecutive nodes are not an edge |

## Change History

- **R20c (F1940)**: new tool.
