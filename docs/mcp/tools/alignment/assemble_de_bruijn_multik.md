# assemble_de_bruijn_multik

Iterative multi-k de Bruijn assembly after IDBA-UD (Peng, Leung, Yiu & Chin 2012, Bioinformatics 28:1420).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_de_bruijn_multik` |
| **Method ID** | `SequenceAssembler.AssembleDeBruijnMultiK` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The first k is the ordinary `assemble_de_bruijn` assembly (its cleaning options apply to that iteration only), or with `firstIterationHashGraph` IDBA's `BuildHashGraph` (k-mers seen at least `minCount` times, `InsertInternalKmers`, read-adjacency edges, unitigs). After every iteration but the last the reads are aligned to the contigs (`HashAligner`: seed k-mers of the contigs of at least `minContigLength` bases at every second position, a read needs one placement with `(int)(length * similar)` matches) and corrected (`CorrectReads`: a contig position is confirmed when the top read vote exceeds four times the second, is at least 4 and a read covers it at least `readLength / 3` bases from its ends; a read with at most `maxMismatch` differences and all bases confirmed is replaced by the contig) unless `correctReads` is false (`--no_correct`). For each further k (previous k', d = k - k') the k-mer set is the k-mers of the previous contigs plus the read k-mers whose d + 1 contained k'-mers are all k'-mers of the first/last `min(k, |contig|)` bases of a re-assembled previous contig (IDBA `IterateHashGraph` / `InsertIterativeKmers`), kept when seen at least `minSupport` times; with `readAdjacencyEdges` (default, as IDBA's `HashGraph`) the edges are the (k+1)-mers of the reads and of the previous contigs whose k-mers are vertices (`InsertExistKmers` + `RefreshEdges`), otherwise every (k-1)-overlap; contigs are the unitigs. The contigs of the last k are returned. Read-adjacency edges and correction need the double-stranded model (`includeReverseComplement: false` uses the earlier k-mer-set rule). With `idbaContigGraph` (opt-in) the pipeline of `idba_ud.cpp` including the contig graph runs: the first iteration is `BuildHashGraph` with k-mer counts; per k the unitigs form a `ContigGraph` that is cleaned by `RemoveDeadEnd(minContigLength)`, `RemoveBubble` + `MergeSimilarPath` (`idbaBubble`), `RemoveLocalLowCoverage(min_cover, minContigLength, 0.1)` and `IterateLocalCoverage` (ratio max(0.5, or 0.2 at the last k, 2 / mean vertex count); `idbaCoverage`); `graph-k` (before the coverage iteration), the corrected contigs and the `LocalAssembler` contigs are the old contigs of the next k. The local assembler (`idbaLocalAssembly`) takes the mates (read 2i+1 of read 2i, so the reads must be consecutive mates) of reads aligned within the local range (min(2 * median, median + 3 * sd) of the estimated insert size) of a contig end, at most three per offset key, and assembles them with k = `idbaInnerMinK`, + `idbaInnerStep`, up to the next k (`RemoveDeadEnd(2k)`, `RemoveBubble`, `IterateCoverage(2k, 1, percentile)`); it is skipped when the insert-size estimate is invalid. `minContigLength` is then IDBA's single `--min_contig`; `clipTips`, `removeBubbles`, `coverageCutoff` and `firstIterationHashGraph` are ignored. Hash-table iteration order is replaced by sorted order (each unitig in its ordinal-smaller orientation) and `std::sort` is libstdc++'s; single thread. `idbaPreCorrection` is `--pre_correction`; scaffolding (`ScaffoldGraph`), the extra read levels and long reads are `assemble_idba_ud`.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.MultiK.cs#L60](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.MultiK.cs#L60)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.1)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input sequence reads (non-ACGT read as A, as assemble_de_bruijn). |
| `kSizes` | array<integer> | Yes | Strictly increasing k sizes (each >= 2), e.g. [21, 41, 61]. |
| `minContigLength` | integer | No | Minimum contig length of the result (bp, default 200 = IDBA-UD --min_contig, idba_ud.cpp:79); intermediate contigs are not filtered. (default: 200) |
| `minSupport` | integer | No | IDBA --min_support: minimum number of read occurrences of an iterative k-mer (>= 1, default 1). (default: 1) |
| `includeReverseComplement` | boolean | No | Double-stranded model (default true). |
| `clipTips` | boolean | No | Tip clipping of the first iteration (default true). |
| `removeBubbles` | boolean | No | Bubble removal of the first iteration (default true). |
| `coverageCutoff` | number | No | Coverage cut-off of the first iteration (Velvet -cov_cutoff; 0 = off). (default: 0) |
| `readAdjacencyEdges` | boolean | No | Hash-graph edges of the later iterations are the read/contig adjacencies (IDBA HashGraph, default true); false = every (k-1)-overlap of the k-mer set. (default: true) |
| `correctReads` | boolean | No | Align the reads to the contigs and correct them between the iterations (IDBA default true; false = --no_correct). (default: true) |
| `similar` | number | No | IDBA --similar: a read aligns with at least (int)(length*similar) matches (default 0.95, in (0, 1]). |
| `maxMismatch` | integer | No | IDBA --max_mismatch: a read is corrected only with at most this many differences from the contig (default 3). |
| `seedKmerSize` | integer | No | IDBA --seed_kmer: seed k-mer size of the read aligner (default 30; reads shorter never align). |
| `firstIterationHashGraph` | boolean | No | First iteration by IDBA BuildHashGraph (k-mers seen >= minCount times + internal k-mers + read edges) instead of assemble_de_bruijn (default false). |
| `minCount` | integer | No | IDBA --min_count of the first-iteration hash graph (default 2, >= 1). |
| `idbaContigGraph` | boolean | No | Run the IDBA-UD ContigGraph stages and LocalAssembler (default false; reads must be consecutive mates for the local assembly; needs includeReverseComplement). |
| `idbaBubble` | boolean | No | Contig graph: bubble removal + MergeSimilarPath (false = IDBA --no_bubble; default true; only with idbaContigGraph). (default: true) |
| `idbaCoverage` | boolean | No | Contig graph: local low-coverage removal (false = IDBA --no_coverage; default true; only with idbaContigGraph). (default: true) |
| `idbaLocalAssembly` | boolean | No | Local assembly of reads whose mates align near contig ends (false = IDBA --no_local; default true; only with idbaContigGraph). (default: true) |
| `idbaInnerMinK` | integer | No | IDBA --inner_mink: first k of the local assembler (default 10, >= 2). |
| `idbaInnerStep` | integer | No | IDBA --inner_step: k step of the local assembler (default 5, >= 1). |
| `idbaPreCorrection` | boolean | No | IDBA --pre_correction: before the main loop assemble at k = (first + last k) / 2, align the reads to those contigs and correct them; the corrected reads feed every iteration (default false; only with idbaContigGraph and correctReads). |

## Output Schema

Same as `assemble_de_bruijn`: `contigs`, `totalReads`, `assembledReads`, `n50`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: kSizes is null |
| — | ArgumentOutOfRangeException: no k size, a size < 2, sizes not strictly increasing, minSupport < 1, minContigLength < 0, minCount < 1, idbaInnerMinK < 2, idbaInnerStep < 1, similar outside (0, 1], maxMismatch < 0, seedKmerSize < 1 |

## Examples

`kSizes = [11, 19]`, 36 error-free reads of 40 bases from a 150-base random genome: contigs equal the core `AssembleDeBruijnMultiK` result (test `AssembleDeBruijnMultiK_Binding_DelegatesToCore`).
