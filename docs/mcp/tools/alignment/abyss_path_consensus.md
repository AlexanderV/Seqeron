# abyss_path_consensus

ABySS 2.3.7 PathConsensus: fills the gaps `A+ nN B+` of contig paths with the paths of the contig graph (constrained search) or with a consensus contig of the aligned alternatives; outputs equal the real binary on 700 generated graphs and 80 abyss-pe libraries.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_path_consensus` |
| **Method ID** | `SequenceAssembler.AbyssPathConsensus` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `PathConsensus` (`MergePaths/PathConsensus.cpp`, `Graph/ConstrainedSearch.h`, `Align/alignGlobal.cc`, `Common/ContigProperties.h`, ABySS 2.3.7). Every gap `t nN v` of a path is a constraint `(t, v, n)`; `constrainedSearch` collects the paths from `t` to `v` of length at most `n + distanceError` (at most 200 paths, 100000 visited vertices). No path: unchanged; more than `branches` paths: not resolved; one path: the gap is replaced by it; two or more: the sequences between the common prefix and suffix are spelled (`mergePath`: k-1 or edge-distance overlaps with a consensus; a mismatch retries after chomping a trailing `n`, then a warning and `n` + the contig) and aligned (Needleman-Wunsch with Gotoh affine gaps: match +5, mismatch -4, open -12, extend -4, IUPAC-aware); with identity of at least `identity` and a length ratio of at least `identity` the alternatives are replaced by a new consensus contig (written to `consensusFasta`: `>name length coverage path,path;path`), an empty branch gives a lower-case consensus. For more than two branches `align(seqs)` of `alignGlobal.h` is progressive and its match count is `min(0, ...)` = 0, so such gaps resolve only with `identity` 0 (the DIALIGN-TX multiple aligner that the binary initialises is not called). `outPath` first lists the contigs used in a consensus and in no path, then the paths with the resolved gaps; new contig names continue after the numeric id of the last path. `stderr` holds the warnings and the six counters.

Verified against apt abyss 2.3.7 on 700 generated sequence-consistent graphs (flank chains, 1-5 alternative middles with substitutions / indels / unrelated sequence, two-contig middles, direct flank edges, edges with mismatching overlaps; 467 consensus contigs, 35 rows with 3+ aligned paths, 21 with warnings, 231 with `-g`) and the PathConsensus steps (`x-5`, `x-7`) of 80 `abyss-pe` libraries: `-o`, `-s`, standard error and `-g` byte for byte (R23a, F2143).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPathConsensus.cs#L34](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPathConsensus.cs#L34)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.15)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fasta` | string | Yes | Contigs in FASTA format, in the order of the vertex lines of `adj` (for `abyss-pe`: `cat x-3.fa x-4.fa`). |
| `adj` | string | Yes | Contig adjacency graph in ADJ format. |
| `paths` | string | Yes | Path file text; a gap is an `nN` node between two contigs. |
| `k` | integer | Yes | `-k` k-mer size. |
| `distanceError` | integer | No | `-d` acceptable error of a distance estimate. (default 6). |
| `branches` | integer | No | `-a` maximum number of sequences to align. (default 4). |
| `identity` | number | No | `-p` minimum identity. (default 0.9). |
| `writeGraph` | boolean | No | `-g`: also return the ADJ graph with the consensus contigs. (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `outPath` | string | The `-o` file. |
| `consensusFasta` | string | The `-s` file (consensus contigs). |
| `stderr` | string | Warnings and the counters `Ambiguous paths`, `Merged`, `No paths`, `Too many paths`, `Too complex`, `Dissimilar`. |
| `graph` | string | The `-g` ADJ graph (empty unless requested). |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option, unknown contig name or an input the real binary aborts on |

## Change History

- **R23a (F2143)**: new tool.
