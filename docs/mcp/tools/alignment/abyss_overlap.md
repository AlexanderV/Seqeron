# abyss_overlap

ABySS 2.3.7 Overlap: for distance estimates between blunt contig ends, finds the sequence overlap, adds the edge to the contig graph or joins the pair through a new gap contig. Equal to the real binary on 240 generated runs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_overlap` |
| **Method ID** | `SequenceAssembler.AbyssOverlap` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `Overlap` (`Overlap/Overlap.cpp`, `Common/Estimate.h`).

Verification against apt abyss 2.3.7: 240 generated runs equal (FASTA, graph and statistics).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssOverlapTool.cs#L137](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssOverlapTool.cs#L137)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.16)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fasta` | string | Yes | Contigs in FASTA format, in graph order. |
| `graph` | string | Yes | Contig overlap graph (any ABySS format). |
| `estimates` | string | Yes | Distance estimates (.dist or DistanceEst dot). |
| `k` | integer | Yes | -k k-mer size. |
| `minOverlap` | integer | No | -m minimum overlap (default 5). |
| `scaffold` | boolean | No | --scaffold (default true). |
| `maskRepeat` | boolean | No | --mask-repeat (default true). |
| `strandSpecific` | boolean | No | --SS. (default: false) |
| `graphFormat` | string | No | Format of the returned graph (default adj). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `fasta` | string | The new gap contigs |
| `graph` | string | The updated graph |
| `stdout` | string | Statistics |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option or an input the real binary aborts on |

## Change History

- **R25a (F2300-F2306)**: new tool.
