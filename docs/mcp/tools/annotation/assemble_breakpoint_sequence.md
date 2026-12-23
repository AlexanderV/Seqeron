# assemble_breakpoint_sequence

Assemble a breakpoint-junction sequence from split-read clipped fragments.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `assemble_breakpoint_sequence` |
| **Method ID** | `StructuralVariantAnalyzer.AssembleBreakpointSequence` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Assembles the clipped sequences of the split reads of one breakpoint (one chromosome and clip side) with the
library's overlap-layout-consensus assembler (the CREST approach of assembling soft-clipped reads): contained
clips are placed inside longer ones, clips overlapping by at least `minOverlap` bases (identity >= 0.9) are
chained, each column is the majority base (`N` on ties). Returns the longest contig, or `null` when no read
carries a clipped sequence.

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.SplitReads.cs#L871](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.SplitReads.cs#L871)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `splitReads` | array | Yes | Split reads `{ readId, chromosome, primaryPosition, supplementaryPosition, clipLength, clippedSequence }` |
| `minOverlap` | integer | No | Minimum overlap (nt) between assembled fragments (default `10`) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string \| null | Assembled breakpoint sequence, or `null` when no reads were supplied |

## Errors

| Code | Message |
|------|---------|
| 1001 | splitReads cannot be null |
| 1001 | minOverlap must be at least 1 |

## Examples

### Example 1: Contained clips

Three clips of 20, 50 and 30 nt; the shorter two are contained in the longest, so the contig is the 50 nt sequence.

**Response:**
```json
{ "sequence": "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTAC" }
```

### Example 2: No reads

**Response:**
```json
{ "sequence": null }
```

## Performance

- **Time Complexity:** O(n^2 L^2) worst case (all-pairs overlap of n clips of length L)
- **Space Complexity:** O(n L)

## See Also

- [find_split_reads](find_split_reads.md) - Detect split reads from soft-clips
- [cluster_split_reads](cluster_split_reads.md) - Cluster split reads into breakpoints
- [find_microhomology](find_microhomology.md) - Microhomology at a junction
