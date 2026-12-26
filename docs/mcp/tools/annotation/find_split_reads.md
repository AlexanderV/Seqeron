# find_split_reads

Find split reads from soft-clipped CIGAR alignments.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_split_reads` |
| **Method ID** | `StructuralVariantAnalyzer.FindSplitReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Parses each alignment's CIGAR string (SAMv1) and emits a split read for every soft clip at least
`minClipLength` long. `supplementaryPosition` is the junction coordinate, the first reference base to the
right of the cut: POS for a left (leading) clip, POS + aligned reference length (M, D, N, =, X) for a right
(trailing) clip. `clipSide` records which end was clipped. Hard-clipped bases are not in SEQ; with SEQ `*`
the clipped sequence is empty. A malformed CIGAR, or one that does not match the SEQ length, is an error.

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.SplitReads.cs#L111](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.SplitReads.cs#L111)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `alignments` | array | Yes | Reads `{ readId, chromosome, position, cigar, sequence }` |
| `minClipLength` | integer | No | Minimum soft-clip length to call a split read (default 20, samblaster `--minClipSize`) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `reads[].readId` | string | Read identifier |
| `reads[].chromosome` | string | Chromosome |
| `reads[].primaryPosition` | integer | Primary alignment position |
| `reads[].supplementaryPosition` | integer | Junction coordinate |
| `reads[].clipLength` | integer | Soft-clip length |
| `reads[].clippedSequence` | string | Clipped sequence |
| `reads[].clipSide` | string | `Left` or `Right` |

## Errors

| Code | Message |
|------|---------|
| 1001 | alignments cannot be null |
| 1001 | Invalid CIGAR, or CIGAR / SEQ length mismatch |

## Examples

### Example 1: Left soft-clip

A `30S70M` read yields one split read with a 30 nt clip at the primary position (clipped sequence = first
30 bases).

### Example 2: Fully matched read

A `100M` read has no soft-clips:

**Response:**
```json
{ "reads": [] }
```

## Performance

- **Time Complexity:** O(Σ|cigar|) over all reads
- **Space Complexity:** O(k) for k split reads

## See Also

- [cluster_split_reads](cluster_split_reads.md) — cluster split reads into breakpoints
- [find_discordant_pairs](find_discordant_pairs.md) — read-pair SV evidence
