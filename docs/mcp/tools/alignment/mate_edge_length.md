# mate_edge_length

Length of the mate-edge of one mate pair (Huson, Reinert & Myers 2002, section 2.2): l(e) = m - (l(B) - p1(f)) - p1(g), where m is the library mean insert, l(B) the length of the contig holding the first mate f, p1(f) its position in that contig and p1(g) the position of the second mate g in the next contig (positions 1-based, 1..length). The per-pair input of bundle_mate_edges.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `mate_edge_length` |
| **Method ID** | `SequenceAssembler.MateEdgeLength` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Length of the mate-edge of one mate pair (Huson, Reinert & Myers 2002, section 2.2): l(e) = m - (l(B) - p1(f)) - p1(g), where m is the library mean insert, l(B) the length of the contig holding the first mate f, p1(f) its position in that contig and p1(g) the position of the second mate g in the next contig (positions 1-based, 1..length). The per-pair input of bundle_mate_edges.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1937](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1937)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `insertMean` | number | Yes | Library mean mate-pair distance m. |
| `contigLength` | integer | Yes | Length l(B) of the contig that contains the first mate (>= 1). |
| `p1F` | integer | Yes | Position p1(f) of the first mate in its contig (1..contigLength). |
| `p1G` | integer | Yes | Position p1(g) of the second mate in the second contig (>= 1). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `length` | number | l(e) = m - (l(B) - p1(f)) - p1(g). |

## Errors

| Code | Message |
|------|---------|
| 4001 | a position is outside 1..length, or the length is not positive |

## Examples

### Example 1: Pair near the contig end

**Tool Call:**
```json
{
  "tool": "mate_edge_length",
  "arguments": {
    "insertMean": 300,
    "contigLength": 1000,
    "p1F": 900,
    "p1G": 50
  }
}
```

**Response:**
```json
{
  "length": 150.0
}
```

### Example 2: Pair far from the contig end

**Tool Call:**
```json
{
  "tool": "mate_edge_length",
  "arguments": {
    "insertMean": 300,
    "contigLength": 1000,
    "p1F": 100,
    "p1G": 60
  }
}
```

**Response:**
```json
{
  "length": -660.0
}
```

## References

- Huson, Reinert & Myers (2002) J ACM 49:603, section 2.1 (mate-edge length).
- [bundle_mate_edges](bundle_mate_edges.md)
