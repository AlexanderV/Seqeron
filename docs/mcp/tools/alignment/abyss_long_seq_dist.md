# abyss_long_seq_dist

ABySS 2.3.7 abyss-longseqdist: links between contigs from alignments of long sequences, as a dot graph.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_long_seq_dist` |
| **Method ID** | `SequenceAssembler.AbyssLongSeqDist` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The stage of `abyss-pe long=` that turns `bwa mem` alignments of long reads or transcripts into distance estimates: the alignments of one query are sorted by their position on the query and every pair on two different contigs, the second not contained in the first, is an edge; the distance and standard deviation are `minGap` and `n` counts the queries. Unmapped and mapping-quality-0 records are skipped. The `abyss-pe` recipe removes the vertex lines (those with `l=`). Port verified against the real binary (R27c).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssLongSeqDist.cs#L24](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssLongSeqDist.cs#L24)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.17)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samLines` | array<string> | Yes | SAM lines, header first. |
| `k` | integer | Yes | -k k-mer size. |
| `minGap` | integer | No | --min-gap (default 200). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `result` | string | The dot graph |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException: null input or no @SQ record |
| - | InvalidOperationException: no alignment lines |

## Examples

One query aligned to `c1` and then to `c2` gives the edge `"c1+" -> "c2+"` with `d=200`.

## Change History

- **B10 P35**: new tool.
