# sga_fm_merge

sga fm-merge of SGA 0.10.15: reads joined by a single irreducible exact overlap in the direction of the join are merged into longer sequences, found with the FM-index and simplified in a small string graph; the output (merged-0, merged-1, ...) equals the program's .merged.fa. As the program states, run sga_filter_reads before it and sga_rmdup after it; a contained read stops the search (error).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_fm_merge` |
| **Method ID** | `SequenceAssembler.SgaFmMerge` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga fm-merge of SGA 0.10.15: reads joined by a single irreducible exact overlap in the direction of the join are merged into longer sequences, found with the FM-index and simplified in a small string graph; the output (merged-0, merged-1, ...) equals the program's .merged.fa. As the program states, run sga_filter_reads before it and sga_rmdup after it; a contained read stops the search (error).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaRmdupMerge.cs#L144](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaRmdupMerge.cs#L144)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads in file order (A, C, G, T). |
| `minOverlap` | integer | No | -m: minimum overlap (default 45). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequences` | array | Merged sequences. |
| `fasta` | string | The FASTA file the program writes. |
| `readCount` | integer | Reads processed. |
