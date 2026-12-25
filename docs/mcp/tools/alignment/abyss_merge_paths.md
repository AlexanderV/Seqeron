# abyss_merge_paths

ABySS 2.3.7 MergePaths (x-4.path1 -> x-4.path2): merges overlapping contig paths by the path overlap graph (--no-greedy) or by greedy extension (--greedy), removes tandem-repeat and subsumed paths; output file, standard output, statistics line and `-g` dot graph equal the real binary on 1000 generated LEN / PATH sets and on 80 abyss-pe libraries.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_merge_paths` |
| **Method ID** | `SequenceAssembler.AbyssMergePaths` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `MergePaths` (`MergePaths/MergePaths.cpp`, `Graph/GraphAlgorithms.h` `remove_transitive_edges`, `Graph/Assemble.h` `assembleDFS`, `Graph/DepthFirstSearch.h`, `Common/ContigPath.h`, ABySS 2.3.7). The real call is `cat x-3.fa.fai x-4.fa.fai | MergePaths -k K -s S -j J -o x-4.path2 - x-4.path1`: `lengths` is the LEN file (contig lengths in bases; a contig measures `length - k + 1` k-mers), `paths` the PATH file (`seed TAB name+ name- nN ...`; a seed shorter than `seedLength` bp is ignored). **No-greedy** (default): every pair of paths that align at a pivot contig gets an edge of the path overlap graph (missing edges are added at forks, transitive edges and small overlaps between branching paths are removed), the unambiguous paths of that graph (`assembleDFS`) are merged by `align`, which fills `nN` gaps with the contigs of the other path (`alignAmbiguous`, `alignAtSeed`, `buildConsensus`, `alignCoordinates`). **Greedy**: every path is extended by repeatedly merging the paths of its contigs. Then paths of tandem-repeat contigs are removed (unless every path is one) and subsumed paths dropped (`identifySubsumedPaths`, including cyclic paths). New path names are one past the largest numeric contig name; paths are sorted. `stats` is the contiguity line the binary writes to standard error (`genomeSize`: LG50 / NG50 columns).

Verified against apt abyss 2.3.7 on 1000 generated LEN / PATH sets (genome walks with tandem repeats, `nN` gaps and gaps standing for contig runs, reverse-complemented pieces, cycles; 500 greedy, 500 no-greedy, 181 with `-g`, 494 with `-s`, 520 with `-G`; 966 change the paths, 77 keep gaps): `-o` file, standard output, statistics and dot graph byte for byte, plus the `x-4.path2` of 44 generated and 36 replayed `abyss-pe` libraries (R23a, F2140-F2142). The binary aborts on invalid input (an unknown id, a pivot that repeats in a path, an ambiguous node inside an alignment); an exception here.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssMergePaths.cs#L40](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssMergePaths.cs#L40)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.15)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `lengths` | string | Yes | LEN file text: `name length ...` per line (the `.fai` of the contigs). |
| `paths` | string | Yes | PATH file text: one `seed TAB node node ...` line per path. |
| `k` | integer | Yes | `-k` k-mer size. |
| `seedLength` | integer | No | `-s` minimum length of a seed contig in bp. (default 0). |
| `genomeSize` | integer | No | `-G` expected genome size (NG50 / LG50 columns). (default 0). |
| `greedy` | boolean | No | `--greedy` (default `--no-greedy`). (default false). |
| `writeGraph` | boolean | No | `-g`: also return the path overlap graph in dot format (forces `--no-greedy`). (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `paths` | array<object> | Merged paths `{id, path}` (sorted by path). |
| `stdout` | string | `Ignored N paths whose seeds are shorter than S bp.` for `seedLength` > 0. |
| `stats` | string | The contiguity statistics (header and row) of standard error. |
| `graph` | string | The `-g` dot graph (empty unless requested). |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option, unknown contig name or an input the real binary aborts on |

## Change History

- **R23a (F2140-F2142)**: new tool.
