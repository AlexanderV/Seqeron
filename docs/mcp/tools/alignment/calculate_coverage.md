# calculate_coverage

Align each read end-to-end without gaps at its minimum-Hamming position on the reference (placed when >= minOverlap bases match; one placement per read) and return per-base coverage depth (samtools depth semantics) as an integer array of length reference.Length. Both strands by default; optionally skip multi-mapped reads, filter by Bowtie 2 mapping quality (`minMapq`, samtools depth `-Q`) and by base quality (`qualities` + `minBaseQuality`, samtools depth `-q`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `calculate_coverage` |
| **Method ID** | `SequenceAssembler.CalculateCoverage` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Align each read end-to-end without gaps at its minimum-Hamming position on the reference (placed when >= minOverlap bases match; one placement per read) and return per-base coverage depth (samtools depth semantics) as an integer array of length reference.Length. Both strands by default; optionally skip multi-mapped reads, filter by Bowtie 2 mapping quality (`minMapq`, samtools depth `-Q`) and by base quality (`qualities` + `minBaseQuality`, samtools depth `-q`).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1369](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1369)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference sequence. |
| `reads` | array<string> | Yes | Reads to map onto reference. |
| `minOverlap` | integer | No | Minimum matching bases required to map a read, >= 1. (default: 20) |
| `includeReverseComplement` | boolean | No | Also align each read's reverse complement (both strands, as Bowtie 2/BWA do by default; `false` = forward strand only, Bowtie 2 `--norc`). (default: true) |
| `excludeMultiMapped` | boolean | No | Skip reads whose best score is reached at more than one locus (equal best/second best = Bowtie 2 MAPQ <= 1; the tie part of `samtools depth -Q 2`). (default: false) |
| `minMapq` | integer | No | Minimum Bowtie 2 mapping quality (`BowtieMapq2`, `unique.h`; ungapped end-to-end best/second-best scores, `--mp 6,2`, constant Q40 without `qualities`) of a counted read = `samtools depth -Q`; 0 = no filter; 2 also drops low-score unique reads (MAPQ 0/1). (default: 0) |
| `qualities` | array<string> | No | Per-read FASTQ quality strings (same count/lengths as `reads`), decoded by the Core `QualitySequence`; set the mismatch penalty for `minMapq` and feed `minBaseQuality`. |
| `minBaseQuality` | integer | No | Minimum Phred base quality of a counted base = `samtools depth -q` (bases with quality < q skipped; reverse-strand reads use the reversed quality string); 0 = no filter; requires `qualities`. (default: 0) |
| `phredOffset` | integer | No | ASCII offset of `qualities`: 33 (default) or 64; any value in [33, 126]. (default: 33) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `coverage` | array<integer> | Per-base coverage depth; coverage[i] is the number of placed reads spanning reference position i. |

## Examples

### Example 1: Two reads

**Tool Call:**
```json
{
  "tool": "calculate_coverage",
  "arguments": {
    "reference": "ACGTACGTAC",
    "reads": [
      "ACGTA",
      "GTACG"
    ],
    "minOverlap": 5
  }
}
```

**Response:**
```json
{
  "coverage": [
    1,
    1,
    2,
    2,
    2,
    1,
    1,
    0,
    0,
    0
  ]
}
```

### Example 2: No reads

**Tool Call:**
```json
{
  "tool": "calculate_coverage",
  "arguments": {
    "reference": "ACGTACGTAC",
    "reads": [],
    "minOverlap": 5
  }
}
```

**Response:**
```json
{
  "coverage": [
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0,
    0
  ]
}
```

### Example 3: Reverse-strand read

`TTGACC` is the reverse complement of `GGTCAA` at [2,8).

```json
{ "tool": "calculate_coverage",
  "arguments": { "reference": "ACGGTCAATGCC", "reads": ["TTGACC"], "minOverlap": 6 } }
```

Response: `{ "coverage": [0,0,1,1,1,1,1,1,0,0,0,0] }` (both strands by default; with `"includeReverseComplement": false` the forward strand only gives all zeros).

## Errors

| Condition | Error |
|-----------|-------|
| `minOverlap` < 1, `minMapq` < 0, `minBaseQuality` < 0, `phredOffset` outside [33, 126] | ArgumentOutOfRangeException |
| `minBaseQuality` > 0 without `qualities`; `qualities` count/length mismatch or invalid character | ArgumentException |

### Example 4: Mapping-quality and base-quality filters

```json
{ "tool": "calculate_coverage",
  "arguments": { "reference": "ACGTACGTAC", "reads": ["ACGTA", "GTACG"], "minOverlap": 5, "minMapq": 2 } }
```

Response: all zeros (both reads multi-map, Bowtie 2 MAPQ <= 1; `"minMapq": 1` keeps them: `[1,1,2,2,2,1,1,0,0,0]`). With `{ "reference": "ACGGTCAATGCC", "reads": ["TTGACC"], "minOverlap": 6, "qualities": ["I#I#I#"], "minBaseQuality": 6 }` the reverse-strand read's reversed qualities give `[0,0,0,1,0,1,0,1,0,0,0,0]` (pysam `samtools depth -a -q 6`).

## Worked Example

Read `ACGTA` matches at positions 0 and 4 and is counted once at the leftmost (0, covers [0,5)); read `GTACG` places at position 2 (covers [2,7)). Depths sum per position. With `excludeMultiMapped: true` the multi-mapped `ACGTA` is skipped: `[0,0,1,1,1,1,1,0,0,0]`. All values cross-checked with `samtools depth -a` (Evidence ASSEMBLY-COVER-001).

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1369](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1369)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
