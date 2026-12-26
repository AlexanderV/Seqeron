# abyss_map

ABySS 2.3.7 abyss-map: aligns each read (or its reverse complement) to its longest exact match on the target FASTA and returns the SAM lines; several equally good matches give mapping quality 0. Equal to the real binary on 160 generated runs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_map` |
| **Method ID** | `SequenceAssembler.AbyssMap` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `abyss-map` (`Map/map.cc`, `FMIndex/FMIndex.h`): longest exact match on either strand, mapping quality 0 for repeated matches, the first suffix-array position.

Verification against apt abyss 2.3.7: 160 generated runs equal.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssMap.cs#L26](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssMap.cs#L26)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.16)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `readNames` | array | Yes | Read names. |
| `reads` | array | Yes | Read sequences, same order. |
| `targetFasta` | string | Yes | Target sequences as a FASTA file with one sequence line per record. |
| `minAlign` | integer | No | -l minimum match length (default 1). |
| `strandSpecific` | boolean | No | --SS: strand from the read name (/1 reverse). (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `result` | array | SAM lines |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option or an input the real binary aborts on |

## Change History

- **R25a (F2300-F2306)**: new tool.
