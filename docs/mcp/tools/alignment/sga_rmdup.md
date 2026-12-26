# sga_rmdup

sga rmdup of SGA 0.10.15: every read is aligned over its full length to the FM-index of the read set (both strands, errorRate mismatches). A read inside a longer read is removed; of identical (or reverse-complement) reads one is kept, the one whose decimal input index sorts first as a string (read 10 before read 2), as the program does. fasta and duplicateFasta are the program's .rmdup.fa and .rmdup.dups.fa byte for byte. Reads are A/C/G/T only (run sga_preprocess first).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_rmdup` |
| **Method ID** | `SequenceAssembler.SgaRmdup` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga rmdup of SGA 0.10.15: every read is aligned over its full length to the FM-index of the read set (both strands, errorRate mismatches). A read inside a longer read is removed; of identical (or reverse-complement) reads one is kept, the one whose decimal input index sorts first as a string (read 10 before read 2), as the program does. fasta and duplicateFasta are the program's .rmdup.fa and .rmdup.dups.fa byte for byte. Reads are A/C/G/T only (run sga_preprocess first).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaRmdupMerge.cs#L63](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaRmdupMerge.cs#L63)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads in file order (A, C, G, T). |
| `readIds` | array | No | Read ids (default r0, r1, ...). |
| `errorRate` | number | No | -e: mismatch fraction allowed between duplicates (default 0 = exact). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `readIds` | array | Read ids. |
| `reads` | array | Read sequences. |
| `numDuplicates` | array | NumDuplicates of each kept read. |
| `substringRemoved` | integer | Reads removed as substrings. |
| `identicalRemoved` | integer | Reads removed as duplicates. |
| `fasta` | string | The FASTA file the program writes. |
| `duplicateFasta` | string | The .rmdup.dups.fa file. |
