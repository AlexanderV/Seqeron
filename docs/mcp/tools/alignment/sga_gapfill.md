# sga_gapfill

sga gapfill of SGA 0.10.15: closes the runs of N in scaffolds (e.g. the output of sga_scaffold2fasta) with walks through the de Bruijn graph of the reads. For k = startKmer, startKmer - 10, ... down to endKmer, the nearest k-mer (within 50 bases) seen more than 3 times on each side of a gap anchors the search over k-mers seen at least 3 times; the walk closest to the gap estimate is used when within 100 bases. Returns the output file (FASTA, or FASTQ for FASTQ input) and the program's counters. Fails where the program crashes (a gap still open and the next k below zero).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_gapfill` |
| **Method ID** | `SequenceAssembler.SgaGapFill` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga gapfill of SGA 0.10.15: closes the runs of N in scaffolds (e.g. the output of sga_scaffold2fasta) with walks through the de Bruijn graph of the reads. For k = startKmer, startKmer - 10, ... down to endKmer, the nearest k-mer (within 50 bases) seen more than 3 times on each side of a gap anchors the search over k-mers seen at least 3 times; the walk closest to the gap estimate is used when within 100 bases. Returns the output file (FASTA, or FASTQ for FASTQ input) and the program's counters. Fails where the program crashes (a gap still open and the next k below zero).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaGapFill.cs#L85](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaGapFill.cs#L85)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `scaffolds` | string | Yes | Text of the scaffold file (FASTA or FASTQ); gaps are upper-case N runs; the file must end with a newline. |
| `reads` | array | Yes | Reads of the FM-index (A, C, G, T). |
| `startKmer` | integer | No | -s first k-mer size (default 91). |
| `endKmer` | integer | No | -e last k-mer size (default 51). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `output` | string | The file the program writes (FASTA, or FASTQ for FASTQ records). |
| `gapsAttempted` | integer | Num gaps attempted. |
| `gapsFilled` | integer | Num gaps filled. |
| `failedNoAnchor` | integer | Failed -- no anchor. |
| `failedNoPath` | integer | Failed -- no haplotype path. |
| `failedSearchAborted` | integer | Failed -- no haplotype, search aborted. |
| `failedWalk` | integer | Failed -- no haplotype, walk failed. |
| `failedSize` | integer | Failed -- assembled size differs from estimate. |
