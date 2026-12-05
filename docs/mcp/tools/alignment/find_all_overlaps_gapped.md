# find_all_overlaps_gapped

Gapped counterpart of find_all_overlaps: for every ordered read pair (i, j), i != j, the best-scoring affine-gap suffix/prefix overlap i -> j that passes minOverlap (matches) and minIdentity (matches/columns), read i ascending then read j ascending. All pairs are aligned (O(N^2 L^2)).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `find_all_overlaps_gapped` |
| **Method ID** | `SequenceAssembler.FindAllOverlapsGapped` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Gapped counterpart of find_all_overlaps: for every ordered read pair (i, j), i != j, the best-scoring affine-gap suffix/prefix overlap i -> j that passes minOverlap (matches) and minIdentity (matches/columns), read i ascending then read j ascending. All pairs are aligned (O(N^2 L^2)).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L84](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L84)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input sequence reads. |
| `minOverlap` | integer | No | Minimum number of matching columns. (default: 20) |
| `minIdentity` | number | No | Minimum identity = matches / alignment columns (0.0-1.0). (default: 0.9) |
| `matchScore` | number | No | Score of a compatible column (default 5, ABySS). |
| `mismatchScore` | number | No | Score of an incompatible column (default -4, ABySS). |
| `gapOpen` | number | No | Score of the first column of a gap, <= 0 (default -12, ABySS). |
| `gapExtend` | number | No | Score of each further gap column, <= 0 (default -4, ABySS). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `overlaps` | array<object> | Gapped overlaps (fields: readIndex1, readIndex2, position1, length1, length2, columns, matches, score, identity, alignedRead1, alignedRead2). |

## Examples

### Example 1: Two reads across a deletion

**Tool Call:**
```json
{
  "tool": "find_all_overlaps_gapped",
  "arguments": {
    "reads": [
      "ATGGCGTGCAAGTTCCGATCCGGATTACAGGCTTAACGGT",
      "CGGATTACAGCTTAACGGTCATTCAGGACCTAAGCTTGCA"
    ],
    "minOverlap": 15,
    "minIdentity": 0.9
  }
}
```

**Response:**
```json
{
  "overlaps": [
    {
      "readIndex1": 0,
      "readIndex2": 1,
      "position1": 20,
      "length1": 20,
      "length2": 19,
      "columns": 20,
      "matches": 19,
      "score": 83.0,
      "identity": 0.95,
      "alignedRead1": "CGGATTACAGGCTTAACGGT",
      "alignedRead2": "CGGATTACA-GCTTAACGGT"
    }
  ]
}
```

## Errors

| Code | Message |
|------|---------|
| 4001 | minOverlap < 1 or minIdentity outside [0, 1] |
| 4002 | ArgumentException: a score is not finite, or gapOpen / gapExtend > 0 |

## Worked Example

Same pair as find_overlap_gapped; the reverse direction (read 2 suffix against read 1 prefix) has no qualifying overlap, so the list has one entry.

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L84](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L84)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
