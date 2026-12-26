# abyss_adj_list

ABySS 2.3.7 AdjList: the contig overlap graph of a contig FASTA (overlaps of k-1 bases; with minOverlap < k-1 also shorter ones between blunt ends), written as adj, dot, gfa1, gfa2, asqg or sam. Equal to the real binary on 181 generated runs; inputs the binary aborts on fail.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_adj_list` |
| **Method ID** | `SequenceAssembler.AbyssAdjList` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `AdjList` (`AdjList/AdjList.cpp`, `Common/SuffixArray.h`, ABySS 2.3.7).

Verification against apt abyss 2.3.7: 181 generated runs equal in all six formats; 39 runs the binary aborts on fail (N in an end k-1 window, m=1, contig not longer than k-1).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssAdjList.cs#L29](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssAdjList.cs#L29)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.16)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fasta` | string | Yes | Contigs in FASTA format (comment: length coverage). |
| `k` | integer | Yes | -k k-mer size. |
| `minOverlap` | integer | No | -m minimum overlap (default 50, 0 = k-1). |
| `strandSpecific` | boolean | No | --SS strand-specific. (default: false) |
| `format` | string | No | Output format: adj (default), dot, gfa1, gfa2, asqg or sam. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `result` | string | The graph |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option or an input the real binary aborts on |

## Change History

- **R25a (F2300-F2306)**: new tool.
