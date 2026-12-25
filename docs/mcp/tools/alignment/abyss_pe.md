# abyss_pe

The abyss-pe pipeline of ABySS 2.3.7 for paired-end libraries, mate-pair libraries (mp=) and long sequences (long=), with the single-process ABYSS or, with np1, mpirun -np 1 ABYSS-P (not B=): ABYSS (FASTQ reads are trimmed with q), AdjList, abyss-filtergraph, MergeContigs, PopBubbles (unitigs), abyss-map, abyss-fixmate, DistanceEst, abyss-todot, Overlap, SimpleGraph, MergePaths, PathOverlap, PathConsensus (contigs), abyss-scaffold (scaffolds), bwa mem and abyss-longseqdist (long scaffolds), abyss-fac and the .md/.html statistics. reads1/reads2 are the first paired-end library; libraries adds further ones. Returns unitigs, contigs, scaffolds, the scaffold graph, the stats table and, with longLibraries, long scaffolds; allFiles also returns every output file. Output files were compared byte for byte with real abyss-pe on 404 generated runs; where real abyss-pe stops with an error (empty histogram, forward-forward library, range N for a mate-pair library, no contigs) the tool fails. Intended for small genomes (the k-mer table, the FM-index and all files are held in memory).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_pe` |
| **Method ID** | `SequenceAssembler.AbyssPeWithLibraries` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Composes the ports of every `abyss-pe` stage (`abyss-pe name=N k=K lib='pe1 pe2' pe1=... [mp=mp1 mp1=...] [long=rna rna=...] [se=S] [np=1] scaffolds scaffolds-graph [long-scaffs] stats`, not `B`). `np1` reproduces `mpirun -np 1 ABYSS-P`; larger `np` is not offered because `ABYSS-P` output then differs between runs on the same input (6 distinct outputs in 12 runs with `-np 2`). `v=-v` changes only stderr and the `@PG` line of the `.sam.gz` alignments, which the tool does not return.

Verification against apt abyss 2.3.7: output files of 184 single-library runs, 120 runs with several libraries / mate pairs / FASTQ and 100 `long=` runs equal the real ones byte for byte, and real failures fail; the `ABYSS-P -np 1` assembler equals the binary on 400 libraries (contigs, bubbles, histogram).

Not ported: `B=` (abyss-bloom-dbg, rresolver), `K=` (paired de Bruijn), `lr=` (needs the external tigmint and arcs programs), `cs`, `db=`, `aligner=` other than `map`.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPe.cs#L253](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssPe.cs#L253)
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
| `genomeSize` | integer | No | G: expected genome size for statistics and scaffolding (0 = not given). |
| `strandSpecific` | boolean | No | ss=1: strand-specific library. |
| `erode` | integer | No | e: ABYSS erosion coverage (default from the k-mer histogram). |
| `erodeStrand` | integer | No | E: ABYSS per-strand erosion coverage. |
| `trimLength` | integer | No | t: ABYSS tip length (default k). |
| `coverage` | integer | No | c: ABYSS minimum contig k-mer coverage. |
| `kmerCoverage` | integer | No | kc: ABYSS minimum k-mer multiplicity. |
| `name` | string | No | name: prefix of the output files (default abyss). |
| `allFiles` | boolean | No | Also return every file the pipeline writes. |
| `quality1` | array | No | FASTQ quality strings of reads1 (omit for FASTA). |
| `quality2` | array | No | FASTQ quality strings of reads2. |
| `trimQuality` | integer | No | q: quality threshold for trimming the ends of FASTQ reads before the assembly (default 3). |
| `maskQuality` | integer | No | Q: mask FASTQ bases below this quality as N in the assembly reads (0 = off). |
| `illuminaQuality` | boolean | No | The quality offset is 64 (ABYSS_OPTIONS=--illumina-quality). |
| `libraries` | array | No | Further libraries: name, reads1, reads2, quality1, quality2, pairedEnd (in lib), matePair (in mp), s, n, l. A mate-pair library needs a single number scaffoldN. |
| `longLibraries` | array | No | long= libraries (name, sequences): long reads or transcripts used to join the scaffolds. |
| `matePairL` | integer | No | L: minimum alignment length of mate-pair-only libraries (default l). |
| `np1` | boolean | No | np=1: assemble unitigs as mpirun -np 1 ABYSS-P does. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `unitigs` | string | name-unitigs.fa |
| `contigs` | string | name-contigs.fa |
| `scaffolds` | string | name-scaffolds.fa |
| `scaffoldGraph` | string | name-scaffolds graph |
| `stats` | string | name-stats.tab (abyss-fac) |
| `files` | array | Every file (name, content) with allFiles |
| `longScaffolds` | string | name-long-scaffs.fa (with longLibraries, else null) |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option or an input the real binary aborts on |

## Change History

- **R25a (F2300-F2306)**: new tool.
- **R27c (F2580-F2585)**: several libraries, mate pairs, FASTQ trimming, long sequences, np=1, .md/.html statistics.
