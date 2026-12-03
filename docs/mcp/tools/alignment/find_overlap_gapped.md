# find_overlap_gapped

Finds the best-scoring gapped suffix-of-sequence1 / prefix-of-sequence2 overlap with an affine-gap overlap alignment (ABySS alignOverlap: match 5, mismatch -4, gap open -12, gap extend -4; IUPAC-compatible bases and N match) and accepts it when matches >= minOverlap and matches/columns >= minIdentity (ABySS MergeContigs defaults 20 and 0.9). Unlike find_overlap (Hamming only) it tolerates insertions and deletions; the optimal-score overlap is reported, not the longest. Returns null if none qualifies.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `find_overlap_gapped` |
| **Method ID** | `SequenceAssembler.FindOverlapGapped` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds the best-scoring gapped suffix-of-sequence1 / prefix-of-sequence2 overlap with an affine-gap overlap alignment (ABySS alignOverlap: match 5, mismatch -4, gap open -12, gap extend -4; IUPAC-compatible bases and N match) and accepts it when matches >= minOverlap and matches/columns >= minIdentity (ABySS MergeContigs defaults 20 and 0.9). Unlike find_overlap (Hamming only) it tolerates insertions and deletions; the optimal-score overlap is reported, not the longest. Returns null if none qualifies.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L54](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L54)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence1` | string | Yes | First sequence (suffix candidate). |
| `sequence2` | string | Yes | Second sequence (prefix candidate). |
| `minOverlap` | integer | No | Minimum number of matching columns. (default: 20) |
| `minIdentity` | number | No | Minimum identity = matches / alignment columns (0.0-1.0). (default: 0.9) |
| `matchScore` | number | No | Score of a compatible column (default 5, ABySS). |
| `mismatchScore` | number | No | Score of an incompatible column (default -4, ABySS). |
| `gapOpen` | number | No | Score of the first column of a gap, <= 0 (default -12, ABySS). |
| `gapExtend` | number | No | Score of each further gap column, <= 0 (default -4, ABySS). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `overlap` | object | The overlap, or null when none qualifies. |

## Examples

### Example 1: Overlap across a 1-base deletion

**Tool Call:**
```json
{
  "tool": "find_overlap_gapped",
  "arguments": {
    "sequence1": "ATGGCGTGCAAGTTCCGATCCGGATTACAGGCTTAACGGT",
    "sequence2": "CGGATTACAGCTTAACGGTCATTCAGGACCTAAGCTTGCA",
    "minOverlap": 15,
    "minIdentity": 0.9
  }
}
```

**Response:**
```json
{
  "overlap": {
    "position1": 20,
    "length1": 20,
    "length2": 19,
    "columns": 20,
    "matches": 19,
    "score": 83.0,
    "identity": 0.95,
    "alignedRead1": "CGGATTACAGGCTTAACGGT",
    "alignedRead2": "CGGATTACA-GCTTAACGGT",
    "readIndex1": 0,
    "readIndex2": 1
  }
}
```

### Example 2: No overlap

**Tool Call:**
```json
{
  "tool": "find_overlap_gapped",
  "arguments": {
    "sequence1": "ACGT",
    "sequence2": "TTTT",
    "minOverlap": 4
  }
}
```

**Response:**
```json
{
  "overlap": null
}
```

## Errors

| Code | Message |
|------|---------|
| 4001 | minOverlap < 1 or minIdentity outside [0, 1] |
| 4002 | ArgumentException: a score is not finite, or gapOpen / gapExtend > 0 |

## Worked Example

The 40-base read 1 and the read 2 = G[20..] with its 11th base deleted overlap over 20 columns of read 1 (positions 20-39): 19 matches and one gap column (`CGGATTACA-GCTTAACGGT`), score 19*5 - 12 = 83, identity 19/20 = 0.95. The ungapped find_overlap finds nothing at identity 0.9.

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L54](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L54)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
