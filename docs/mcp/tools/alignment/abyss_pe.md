# abyss_pe

The abyss-pe pipeline of ABySS 2.3.7 for one forward-reverse paired-end library, with the single-process ABYSS (neither np nor B): ABYSS, AdjList, abyss-filtergraph, MergeContigs, PopBubbles (unitigs), abyss-map, abyss-fixmate, DistanceEst, Overlap, SimpleGraph, MergePaths, PathOverlap, PathConsensus (contigs), abyss-scaffold (scaffolds) and abyss-fac. Returns unitigs, contigs, scaffolds, the scaffold graph and the stats table; allFiles also returns every intermediate file. Every output file was compared byte for byte with real abyss-pe on 184 generated libraries (graph formats dot/adj/gfa1/gfa2, strand-specific, unpaired reads, diploid genomes, k 21-64); where real abyss-pe stops with an error (empty histogram, not forward-reverse, no contigs) the tool fails. FASTA reads only (no quality trimming). Intended for small genomes (the k-mer table, the FM-index and all files are held in memory).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_pe` |
| **Method ID** | `SequenceAssembler.AbyssPe` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Composes the ports of every `abyss-pe` stage for one forward-reverse paired-end library with the single-process `ABYSS` (`abyss-pe name=N k=K lib=L L="p1 p2" [se=S] scaffolds scaffolds-graph stats`, neither `np` nor `B`; `np=1` runs `ABYSS-P`, whose contig order differs and is not reproduced): ABYSS (k-mer hash order of the binary), AdjList, abyss-filtergraph, MergeContigs, PopBubbles, MergeContigs, abyss-map, abyss-fixmate, DistanceEst, abyss-todot, Overlap, SimpleGraph, abyss-index, MergePaths, PathOverlap, PathConsensus, MergeContigs, PathOverlap, abyss-map, abyss-fixmate, DistanceEst, abyss-scaffold, PathConsensus, MergeContigs, PathOverlap, abyss-fac.

Verification against apt abyss 2.3.7: Every output file (`x-1.fa` .. `x-8.fa`, graphs, path, dist, histogram and stats files) of 184 generated libraries equals the real run byte for byte; the 44 runs that abyss-pe aborts fail in the tool too (R25a). Frozen corpus: 78 of those libraries.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPe.cs#L171](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPe.cs#L171)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.16)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads1` | array | Yes | Read 1 of every pair (FASTA sequences). |
| `reads2` | array | Yes | Read 2 of every pair, same order. |
| `k` | integer | Yes | k: the k-mer size (5-192). |
| `singleReads` | array | No | se: unpaired reads, used by the k-mer assembly only. |
| `s` | integer | No | s: minimum seed contig length (default 1000). |
| `n` | integer | No | n: minimum number of pairs (default 10). |
| `l` | integer | No | l: minimum alignment length (default 40). |
| `scaffoldS` | string | No | S: scaffolding seed length or range min-max (default 100-5000). |
| `scaffoldN` | string | No | N: scaffolding number of pairs or range (default 15-20). |
| `graph` | string | No | graph: adj, dot (default), gfa1 or gfa2. |
| `m` | integer | No | m: minimum AdjList overlap (default k-1 for k <= 50, else 50). |
| `p` | number | No | p: minimum identity of bubble branches (default 0.9). |
| `a` | integer | No | a: maximum branches of a bubble (default: the binaries' 2 / 4). |
| `b` | integer | No | b: bubble length of ABYSS and PopBubbles (default 3k / 10000). |
| `d` | integer | No | d: SimpleGraph distance error (default 6). |
| `genomeSize` | integer | No | G: expected genome size for statistics and scaffolding (0 = not given). (default: 0) |
| `strandSpecific` | boolean | No | ss=1: strand-specific library. (default: false) |
| `erode` | integer | No | e: ABYSS erosion coverage (default from the k-mer histogram). |
| `erodeStrand` | integer | No | E: ABYSS per-strand erosion coverage. |
| `trimLength` | integer | No | t: ABYSS tip length (default k). |
| `coverage` | integer | No | c: ABYSS minimum contig k-mer coverage. |
| `kmerCoverage` | integer | No | kc: ABYSS minimum k-mer multiplicity. (default: 0) |
| `name` | string | No | name: prefix of the output files (default abyss). |
| `allFiles` | boolean | No | Also return every file the pipeline writes. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `unitigs` | string | name-unitigs.fa |
| `contigs` | string | name-contigs.fa |
| `scaffolds` | string | name-scaffolds.fa |
| `scaffoldGraph` | string | name-scaffolds graph |
| `stats` | string | name-stats.tab (abyss-fac) |
| `files` | array | Every file (name, content) with allFiles |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option or an input the real binary aborts on |

## Change History

- **R25a (F2300-F2306)**: new tool.
