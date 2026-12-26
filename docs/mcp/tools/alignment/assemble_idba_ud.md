# assemble_idba_ud

The whole idba_ud program (Peng et al. 2012; loneknightpy/idba release/idba_ud.cpp, graph/scaffold_graph.cpp, assembly/assembly_utility.cpp, basic/math.cpp) on in-memory reads: the contig-graph multi-k assembly of assemble_de_bruijn_multik (BuildHashGraph, ContigGraph stages, CorrectReads, LocalAssembler; the reads must be consecutive mates) with --pre_correction (preCorrection: one assembly at k = (first + last k) / 2, alignment and read correction before the main loop), the long reads (--long_read) and the reads of the extra levels (--read_level_2..5, extraLibraries) as uncorrected k-mer sources of every hash graph, then the Scaffold stage on the contigs of the last k (all lengths): per library (the reads are level 0, extraLibraries the levels 2-5) the reads are aligned (unique placements, --similar, --seed_kmer), the insert size is estimated (EstimateDistance, rejected when median < 0 or sd > 2 median), pairs of two different contigs longer than minContigLength become scaffold-graph pairs, BuildEdges + FilterEdges(minPairs, 4 sd) + ParseEdges (edges below 0.3 of the expected pair count, ExpectedEdges with the table normal CDF of math.cpp, or with distance > 0.75 median or < -2 sd - k are dropped) + RemoveTransitiveConnections + Assemble (a vertex is extended while it has exactly one edge and the next vertex exactly one back edge) per level, the paths of a level are the vertices of the next; gaps are runs of N, negative gaps overlap. Single thread; hash-table order replaced by sorted order; a trailing odd read of a library is ignored. Not modelled: ParseEdges(is_uneven), AssembleMulti (never called by idba_ud).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_idba_ud` |
| **Method ID** | `SequenceAssembler.AssembleIdbaUd` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The whole idba_ud program (Peng et al. 2012; loneknightpy/idba release/idba_ud.cpp, graph/scaffold_graph.cpp, assembly/assembly_utility.cpp, basic/math.cpp) on in-memory reads: the contig-graph multi-k assembly of assemble_de_bruijn_multik (BuildHashGraph, ContigGraph stages, CorrectReads, LocalAssembler; the reads must be consecutive mates) with --pre_correction (preCorrection: one assembly at k = (first + last k) / 2, alignment and read correction before the main loop), the long reads (--long_read) and the reads of the extra levels (--read_level_2..5, extraLibraries) as uncorrected k-mer sources of every hash graph, then the Scaffold stage on the contigs of the last k (all lengths): per library (the reads are level 0, extraLibraries the levels 2-5) the reads are aligned (unique placements, --similar, --seed_kmer), the insert size is estimated (EstimateDistance, rejected when median < 0 or sd > 2 median), pairs of two different contigs longer than minContigLength become scaffold-graph pairs, BuildEdges + FilterEdges(minPairs, 4 sd) + ParseEdges (edges below 0.3 of the expected pair count, ExpectedEdges with the table normal CDF of math.cpp, or with distance > 0.75 median or < -2 sd - k are dropped) + RemoveTransitiveConnections + Assemble (a vertex is extended while it has exactly one edge and the next vertex exactly one back edge) per level, the paths of a level are the vertices of the next; gaps are runs of N, negative gaps overlap. Single thread; hash-table order replaced by sorted order; a trailing odd read of a library is ignored. Not modelled: ParseEdges(is_uneven), AssembleMulti (never called by idba_ud).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.IdbaScaffold.cs#L59](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.IdbaScaffold.cs#L59)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Paired reads (mates adjacent: read 2i and 2i + 1), the --read file; level 0 of the scaffolding (original, uncorrected reads). |
| `kSizes` | array<integer> | Yes | Strictly increasing k sizes (each >= 2), e.g. [20, 40, 60, 80, 100]. |
| `minContigLength` | integer | No | IDBA --min_contig (default 200): dead-end length, aligner index, local-contig filter, output filter, scaffold pair filter. |
| `minSupport` | integer | No | IDBA --min_support (>= 1, default 1). (default: 1) |
| `minCount` | integer | No | IDBA --min_count of the first hash graph (>= 1, default 2). (default: 2) |
| `correctReads` | boolean | No | Align and correct the reads between the iterations (false = --no_correct; also disables pre-correction). (default: true) |
| `similar` | number | No | IDBA --similar (default 0.95). |
| `maxMismatch` | integer | No | IDBA --max_mismatch (default 3). |
| `seedKmerSize` | integer | No | IDBA --seed_kmer (default 30). |
| `bubble` | boolean | No | Bubble removal + MergeSimilarPath (false = --no_bubble). (default: true) |
| `coverage` | boolean | No | Local low-coverage removal (false = --no_coverage). (default: true) |
| `localAssembly` | boolean | No | Local assembly (false = --no_local). (default: true) |
| `innerMinK` | integer | No | IDBA --inner_mink (default 10). |
| `innerStep` | integer | No | IDBA --inner_step (default 5). |
| `preCorrection` | boolean | No | IDBA --pre_correction (default false). |
| `scaffold` | boolean | No | Run the scaffolding stage (default true; false = contigs only). |
| `minPairs` | integer | No | IDBA --min_pairs (default 3). |
| `extraLibraries` | array<array<string>> | No | Paired-read libraries of --read_level_2..5 (at most 4), each with adjacent mates; they are also assembly input as long reads. |
| `longReads` | array<string> | No | --long_read sequences (assembly input only). |
| `throwOnReferenceUndefinedNormalCdf` | boolean | No | false (default) = a NaN/infinite normal-CDF argument of the scaffolder (insert-size sd = 0) evaluates to its limit; true = fail like the reference, whose NormalCDF reads normal_cdf_table[INT_MIN] and crashes (real idba_ud 1.1.3: segmentation fault). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `assembly` | object | contig.fa: contigs, totalReads, assembledReads, n50, longestContig, totalLength. |
| `scaffoldLevels` | array | Per level: scaffolds, libraryMean, libraryStdDev (null when the library was rejected), edges. |
| `finalScaffolds` | array | The scaffolds of the last level. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (no k size, k sizes not strictly increasing, more than four extra libraries, minSupport < 1, minCount < 1, minPairs < 0, similar outside (0, 1]); the message names the parameter |

## References

- IDBA-UD `idba_ud.cpp` `main` (`--pre_correction`), `Scaffold`, `AddPairs`; `graph/scaffold_graph.cpp`; `basic/math.cpp` `NormalCDF`; oracle `tools/review/oracles/B10/idba_scaffold_oracle.py` (150 scaffolding + 140 whole-program cases).
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
