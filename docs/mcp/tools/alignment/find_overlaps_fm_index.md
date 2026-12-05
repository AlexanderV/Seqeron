# find_overlaps_fm_index

SGA sga overlap on a read set (Simpson & Durbin 2010): builds the FM-index (BWT of the $-terminated reads and of the reversed reads) and searches every read against it with the four SGA queries (suffix/prefix x forward/reverse complement); overlaps are collected as suffix-array interval blocks, sub-maximal blocks are removed (longest overlap per target read), and with irreducibleOnly the transitive blocks are dropped (processIrreducibleBlocks). errorRate 0 = exact search (findOverlapBlocksExact); > 0 = seeded mismatch search (findOverlapBlocksInexact; seedLength 0 guarantees every overlap with at most errorRate x length mismatches). Reads over A/C/G/T. Node ids = read*2 + orientation (1 = reverse complement) unless bothStrands = false. Also reports SGA's isSubstring flags, identical read pairs and the contained reads. Identical edges to the suffix-array path (find_all_overlaps on both strands) when not irreducible.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `find_overlaps_fm_index` |
| **Method ID** | `SequenceAssembler.FindOverlapsFmIndex` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

SGA sga overlap on a read set (Simpson & Durbin 2010): builds the FM-index (BWT of the $-terminated reads and of the reversed reads) and searches every read against it with the four SGA queries (suffix/prefix x forward/reverse complement); overlaps are collected as suffix-array interval blocks, sub-maximal blocks are removed (longest overlap per target read), and with irreducibleOnly the transitive blocks are dropped (processIrreducibleBlocks). errorRate 0 = exact search (findOverlapBlocksExact); > 0 = seeded mismatch search (findOverlapBlocksInexact; seedLength 0 guarantees every overlap with at most errorRate x length mismatches). Reads over A/C/G/T. Node ids = read*2 + orientation (1 = reverse complement) unless bothStrands = false. Also reports SGA's isSubstring flags, identical read pairs and the contained reads. Identical edges to the suffix-array path (find_all_overlaps on both strands) when not irreducible.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.FmIndex.cs#L1133](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.FmIndex.cs#L1133)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Input reads over A, C, G, T (case-insensitive). |
| `minOverlap` | integer | No | Minimum overlap (SGA -m, default 45); at least 2. (default: 45) |
| `errorRate` | number | No | Error rate (SGA -e): mismatches per overlap length, [0, 1); 0 = exact. (default: 0) |
| `irreducibleOnly` | boolean | No | Keep only irreducible overlaps (SGA default); false (default here) = all overlaps. (default: false) |
| `bothStrands` | boolean | No | Both strands (default): node id = read*2 + orientation; false = single-strand edges read -> read. (default: true) |
| `seedLength` | integer | No | SGA -l seed length of the inexact search (0 = computed). (default: 0) |
| `seedStride` | integer | No | SGA -s seed stride (0 = the seed length). (default: 0) |
| `maxSeeds` | integer | No | Abort a read's inexact search above this many live seeds (-1 = never). (default: -1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `overlaps` | array | Dovetail overlaps {readIndex1, readIndex2, overlapLength, position1, position2}, sorted by (from, to). |
| `isSubstring` | array | Per read: SGA OverlapResult.isSubstring (the read lies inside another read). |
| `identical` | array | Pairs {read, other} of identical or reverse-complement-identical reads. |
| `containedReads` | array | Per read: removed by SGA containment handling (substring, or later of an identical pair). |
| `searchAborted` | array | Reads whose inexact search was aborted by maxSeeds. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- SGA `sga overlap` (`OverlapAlgorithm::overlapReadExact/overlapReadInexact`, `OverlapBlock`, `BWTAlgorithms`); oracle `tools/review/oracles/B10/sga_fmindex_oracle.py`.
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
