# align_reads

Indexes the reference once (the role of bowtie2-build) and aligns every read with the Bowtie 2 heuristic search: each result equals align_read for the same reference, read, quality and name (a read without a name is seeded with its 0-based index, as bowtie2 does). Results are in input order (aligned = false for an unaligned read). Use align_read for the gap / penalty switches.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `align_reads` |
| **Method ID** | `SequenceAssembler.Bowtie2ReferenceIndex.AlignReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Indexes the reference once (the role of bowtie2-build) and aligns every read with the Bowtie 2 heuristic search: each result equals align_read for the same reference, read, quality and name (a read without a name is seeded with its 0-based index, as bowtie2 does). Results are in input order (aligned = false for an unaligned read). Use align_read for the gap / penalty switches.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Bowtie2ReferenceIndex.cs#L47](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Bowtie2ReferenceIndex.cs#L47)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference sequence. |
| `reads` | array | Yes | Read sequences. |
| `qualities` | array | No | FASTQ quality strings, one per read (optional). |
| `readNames` | array | No | Read names, one per read (optional; part of the per-read random seed). Omitted or empty names = the 0-based read index, as bowtie2 names unnamed reads. |
| `includeReverseComplement` | boolean | No | Also align the reverse complements (default true; false = --norc). (default: true) |
| `phredOffset` | integer | No | ASCII offset of the qualities (default 33). (default: 33) |
| `placementMode` | string | No | 'end-to-end' (default) or 'local' (--local). (default: end-to-end) |
| `preset` | string | No | Preset: very-fast, fast, sensitive (default), very-sensitive, optionally with -local. |
| `globalSeed` | integer | No | --seed global random seed (default 0). (default: 0) |
| `noForward` | boolean | No | --nofw: do not align the forward strand. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `alignments` | array | one `align_read` result per read, input order |
| `aligned` | integer | number of aligned reads |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- Bowtie 2 2.5.2 (`bowtie2-build` + `bowtie2`); see `align_read`.
