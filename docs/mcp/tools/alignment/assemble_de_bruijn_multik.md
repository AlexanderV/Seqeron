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

The first k is the ordinary `assemble_de_bruijn` assembly (its cleaning options apply to that iteration only), or with `firstIterationHashGraph` IDBA's `BuildHashGraph` (k-mers seen at least `minCount` times, `InsertInternalKmers`, read-adjacency edges, unitigs). After every iteration but the last the reads are aligned to the contigs (`HashAligner`: seed k-mers of the contigs of at least `minContigLength` bases at every second position, a read needs one placement with `(int)(length * similar)` matches) and corrected (`CorrectReads`: a contig position is confirmed when the top read vote exceeds four times the second, is at least 4 and a read covers it at least `readLength / 3` bases from its ends; a read with at most `maxMismatch` differences and all bases confirmed is replaced by the contig) unless `correctReads` is false (`--no_correct`). For each further k (previous k', d = k - k') the k-mer set is the k-mers of the previous contigs plus the read k-mers whose d + 1 contained k'-mers are all k'-mers of the first/last `min(k, |contig|)` bases of a re-assembled previous contig (IDBA `IterateHashGraph` / `InsertIterativeKmers`), kept when seen at least `minSupport` times; with `readAdjacencyEdges` (default, as IDBA's `HashGraph`) the edges are the (k+1)-mers of the reads and of the previous contigs whose k-mers are vertices (`InsertExistKmers` + `RefreshEdges`), otherwise every (k-1)-overlap; contigs are the unitigs. The contigs of the last k are returned. Read-adjacency edges and correction need the double-stranded model (`includeReverseComplement: false` uses the earlier k-mer-set rule). With `idbaContigGraph` (opt-in) the pipeline of `idba_ud.cpp` including the contig graph runs: the first iteration is `BuildHashGraph` with k-mer counts; per k the unitigs form a `ContigGraph` that is cleaned by `RemoveDeadEnd(minContigLength)`, `RemoveBubble` + `MergeSimilarPath` (`idbaBubble`), `RemoveLocalLowCoverage(min_cover, minContigLength, 0.1)` and `IterateLocalCoverage` (ratio max(0.5, or 0.2 at the last k, 2 / mean vertex count); `idbaCoverage`); `graph-k` (before the coverage iteration), the corrected contigs and the `LocalAssembler` contigs are the old contigs of the next k. The local assembler (`idbaLocalAssembly`) takes the mates (read 2i+1 of read 2i, so the reads must be consecutive mates) of reads aligned within the local range (min(2 * median, median + 3 * sd) of the estimated insert size) of a contig end, at most three per offset key, and assembles them with k = `idbaInnerMinK`, + `idbaInnerStep`, up to the next k (`RemoveDeadEnd(2k)`, `RemoveBubble`, `IterateCoverage(2k, 1, percentile)`); it is skipped when the insert-size estimate is invalid. `minContigLength` is then IDBA's single `--min_contig`; `clipTips`, `removeBubbles`, `coverageCutoff` and `firstIterationHashGraph` are ignored. Contigs come in the record order and strand of `idba_ud --num_threads 1` (`contig.fa`): IDBA's chained k-mer hash table, its prefix-partitioned first graph and libstdc++'s `std::sort` are ported; trailing non-ACGT of a read is trimmed (`TrimN`) and inner non-ACGT read as A. Without `idbaContigGraph` the hash-graph unitigs (not an `idba_ud` output) are reported on the ordinal-smaller strand, sorted. `idbaPreCorrection` is `--pre_correction`; scaffolding (`ScaffoldGraph`), the extra read levels and long reads are `assemble_idba_ud`.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.MultiK.cs#L60](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.MultiK.cs#L60)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.1)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input reads (non-ACGT read as A). |
| `kSizes` | array<integer> | Yes | Strictly increasing k sizes, each >= 2. |
| `minContigLength` | integer | No | Result contig length filter (default 200 = IDBA-UD `--min_contig`, `idba_ud.cpp:79`; the former 100 stays available explicitly). |
| `minSupport` | integer | No | IDBA `--min_support` (default 1). |
| `includeReverseComplement` | boolean | No | Double-stranded model (default true). |
| `clipTips` | boolean | No | Tip clipping of the first iteration (default true). |
| `removeBubbles` | boolean | No | Bubble removal of the first iteration (default true). |
| `coverageCutoff` | number | No | Coverage cut-off of the first iteration (0 = off). |
| `readAdjacencyEdges` | boolean | No | Hash-graph edges of the later iterations are read/contig adjacencies (default true, IDBA); false = every (k-1)-overlap. |
| `correctReads` | boolean | No | Align and correct the reads between the iterations (default true, IDBA; false = `--no_correct`). |
| `similar` | number | No | IDBA `--similar` (default 0.95, in (0, 1]). |
| `maxMismatch` | integer | No | IDBA `--max_mismatch` (default 3). |
| `seedKmerSize` | integer | No | IDBA `--seed_kmer` (default 30; shorter reads never align). |
| `firstIterationHashGraph` | boolean | No | First iteration by IDBA `BuildHashGraph` instead of `assemble_de_bruijn` (default false; IDBA's contig-graph cleaning that follows is the separate `idbaContigGraph` stage below). |
| `minCount` | integer | No | IDBA `--min_count` of the first-iteration hash graph (default 2, >= 1). |
| `idbaContigGraph` | boolean | No | Run the IDBA-UD contig-graph stages and `LocalAssembler` (default false; reads = consecutive mates; needs `includeReverseComplement`). |
| `idbaBubble` | boolean | No | Contig-graph bubble removal + `MergeSimilarPath` (false = `--no_bubble`; default true). |
| `idbaCoverage` | boolean | No | Contig-graph local low-coverage removal (false = `--no_coverage`; default true). |
| `idbaLocalAssembly` | boolean | No | Local assembly of mates of reads aligned near contig ends (false = `--no_local`; default true). |
| `idbaInnerMinK` | integer | No | `--inner_mink`, first local k (default 10, >= 2). |
| `idbaInnerStep` | integer | No | `--inner_step`, local k step (default 5, >= 1). |
| `idbaPreCorrection` | boolean | No | `--pre_correction`: assemble at k = (first + last k) / 2 and correct the reads before the main loop (default false; with `idbaContigGraph` and `correctReads`). |

## Output Schema

Same as `assemble_de_bruijn`: `contigs`, `totalReads`, `assembledReads`, `n50`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: kSizes is null |
| — | ArgumentOutOfRangeException: no k size, a size < 2, sizes not strictly increasing, minSupport < 1, minContigLength < 0, minCount < 1, idbaInnerMinK < 2, idbaInnerStep < 1, similar outside (0, 1], maxMismatch < 0, seedKmerSize < 1 |

## Examples

`kSizes = [11, 19]`, 36 error-free reads of 40 bases from a 150-base random genome: contigs equal the core `AssembleDeBruijnMultiK` result (test `AssembleDeBruijnMultiK_Binding_DelegatesToCore`).
