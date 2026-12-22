# abyss_pop_bubbles

ABySS 2.3.7 PopBubbles: finds the simple bubbles of a contig adjacency graph and pops those whose branches are similar (global alignment identity), optionally scaffolding over the others; stdout, graph and counters equal the real binary on 800 generated graphs and 80 abyss-pe libraries.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_pop_bubbles` |
| **Method ID** | `SequenceAssembler.AbyssPopBubbles` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `PopBubbles` (`PopBubbles/PopBubbles.cpp`, `Graph/PopBubbles.h`, `Graph/ContigGraphAlgorithms.h`, `Align/alignGlobal.cc`, ABySS 2.3.7). `discoverBubbles` (topological order of the graph, `isBubble`) finds the bubbles; `popSimpleBubble` accepts a vertex whose branches are single contigs with one in and one out edge that all end at the same tail (otherwise `Complex`), at most `maxBranches` branches (`Too many`), every branch shorter than `bubbleLength` (`Too long`) and an identity of at least `identity` (`Dissimilar`): the identity is the global alignment of the branch sequences without the overlaps with the neighbours (progressive for more than two, match count 0) combined with the overlap lengths; the branch with the highest coverage stays, the others are popped. `minCoverage` removes contigs whose mean k-mer coverage (coverage / (length - k + 1)) is lower. `scaffold` adds an edge over a bubble that is not popped (distance of the longest path) and lists its inner contigs as popped. Standard output lists the popped contigs sorted by contig index (or the dot graph of the bubbles with `bubbleGraph`); with `writeGraph` the popped contigs are removed, `assemble` / `assemble_stranded` merges the unambiguous paths (named one past the largest numeric contig name; with `scaffold` the gap sizes are added) and the updated ADJ graph is returned.

Verified against apt abyss 2.3.7 on 800 generated graphs (sequence-consistent flank chains with 2-5 single-contig branches, long branches, two-contig branches, decoys, low coverage; 273 scaffold, 431 with `-g`, bubbles 1390, popped 273): standard output, `-g` graph and the `-v` summary line equal; and on the PopBubbles step of 80 `abyss-pe` libraries (R23a, F2144). In all 80 libraries `x-2.path` is empty: the 4 of 36 libraries of the R19e corpus whose unitigs differ from the ABYSS output are explained by `abyss_filter_graph`.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPopBubbles.cs#L39](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPopBubbles.cs#L39)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.15)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fasta` | string | Yes | Contigs in FASTA format (read only when `identity` > 0). |
| `adj` | string | Yes | Contig adjacency graph in ADJ format. |
| `k` | integer | Yes | `-k` k-mer size. |
| `maxBranches` | integer | No | `-a` maximum number of branches. (default 2). |
| `bubbleLength` | integer | No | `-b` pop bubbles whose branches are shorter than this. (default 10000). |
| `identity` | number | No | `-p` minimum identity (0 pops without aligning). (default 0.9). |
| `minCoverage` | number | No | `-c` remove contigs with a lower mean k-mer coverage. (default 0). |
| `scaffold` | boolean | No | `--scaffold`. (default false). |
| `strandSpecific` | boolean | No | `--SS`. (default false). |
| `writeGraph` | boolean | No | `-g`: remove the popped contigs, assemble paths, return the graph. (default false). |
| `bubbleGraph` | boolean | No | `--bubble-graph`. (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `stdout` | string | Popped contig names (or the bubble graph), then the assembled paths with `writeGraph`. |
| `popped` | array<string> | Popped contig names, sorted by contig index. |
| `bubbles` | integer | Bubbles found. |
| `poppedBubbles` | integer | Bubbles popped. |
| `scaffolded` | integer | Bubbles scaffolded. |
| `complex` | integer | Bubbles that are not simple. |
| `tooLong` | integer | Bubbles with a branch that is too long. |
| `tooMany` | integer | Bubbles with too many branches. |
| `dissimilar` | integer | Bubbles with insufficient identity. |
| `graph` | string | The `-g` ADJ graph (empty unless requested). |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option, unknown contig name or an input the real binary aborts on |

## Change History

- **R23a (F2144)**: new tool.
