# abyss_merge_contigs

ABySS 2.3.7 MergeContigs: writes the contigs in no path and spells every path (consensus over the edge overlap, overlap alignment fallback, else a single n); writeGraph also returns the updated graph. Equal to the real binary on 204 generated runs; inputs the binary aborts on fail.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_merge_contigs` |
| **Method ID** | `SequenceAssembler.AbyssMergeContigs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `MergeContigs` (`MergePaths/MergeContigs.cpp`) over a whole contig graph; the join is the literal port of F1372.

Verification against apt abyss 2.3.7: 204 generated runs equal (FASTA and -g graph); 30 aborted runs fail.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssMergeContigs.cs#L38](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssMergeContigs.cs#L38)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.16)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fasta` | string | Yes | Contigs in FASTA format. |
| `paths` | string | Yes | Paths: id TAB node node ... (name+, name-, nN). |
| `k` | integer | Yes | -k k-mer size. |
| `graph` | string | No | Contig overlap graph (any ABySS format); omit for overlaps of k-1. |
| `onlyMerged` | boolean | No | --merged: only the merged contigs. (default: false) |
| `writeGraph` | boolean | No | -g: also return the updated graph. (default: false) |
| `graphFormat` | string | No | Format of the returned graph (default dot). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `fasta` | string | The -o file |
| `graph` | string | The -g graph (empty unless writeGraph) |
| `warnings` | array | Joins that fell back to a single n |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option or an input the real binary aborts on |

## Change History

- **R25a (F2300-F2306)**: new tool.
