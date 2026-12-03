# transitive_reduce_links

Transitive reduction of bundled scaffold links (Huson, Reinert & Myers 2002, section 2.3): edges are tried longest first (ties: input order); an edge is removed when a path of at most maxMateEdges mate-edges through other contigs implies it within c standard deviations (the link's stdDev = sigma(e)), and its weight is added to the links of that path. Surviving links keep their input order. scaffold_contigs applies this itself with transitiveReduction = true.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `transitive_reduce_links` |
| **Method ID** | `SequenceAssembler.TransitiveReduceLinks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Transitive reduction of bundled scaffold links (Huson, Reinert & Myers 2002, section 2.3): edges are tried longest first (ties: input order); an edge is removed when a path of at most maxMateEdges mate-edges through other contigs implies it within c standard deviations (the link's stdDev = sigma(e)), and its weight is added to the links of that path. Surviving links keep their input order. scaffold_contigs applies this itself with transitiveReduction = true.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L2380](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L2380)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigLengths` | array<integer> | Yes | Contig lengths (the contig-edge lengths). |
| `links` | array<object> | Yes | Bundled links {contig1, contig2, gapSize, contig1Reversed?, contig2Reversed?, weight?, stdDev?}. |
| `c` | number | No | The constant C of section 2.3, finite and >= 0 (default 3). (default: 3.0) |
| `maxMateEdges` | integer | No | Maximum number of mate-edges in a reduction path (>= 2, default 5). (default: 5) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `links` | array<object> | Surviving links `{contig1, contig2, gapSize, contig1Reversed, contig2Reversed, weight, stdDev}` in input order; a removed link's weight is added to the links of its implying path. |

## Errors

| Code | Message |
|------|---------|
| 4001 | contigLengths or links is null |
| 4002 | c must be finite and >= 0 |
| 4003 | maxMateEdges must be >= 2 |

## Examples

### Example 1: Long edge implied by a two-link path

**Tool Call:**
```json
{
  "tool": "transitive_reduce_links",
  "arguments": {
    "contigLengths": [
      10,
      10,
      10
    ],
    "links": [
      {
        "contig1": 0,
        "contig2": 1,
        "gapSize": 5,
        "weight": 1,
        "stdDev": 1
      },
      {
        "contig1": 1,
        "contig2": 2,
        "gapSize": 5,
        "weight": 1,
        "stdDev": 1
      },
      {
        "contig1": 0,
        "contig2": 2,
        "gapSize": 20,
        "weight": 3,
        "stdDev": 1
      }
    ]
  }
}
```

**Response:**
```json
{
  "links": [
    {
      "contig1": 0,
      "contig2": 1,
      "gapSize": 5,
      "contig1Reversed": false,
      "contig2Reversed": false,
      "weight": 4,
      "stdDev": 1.0
    },
    {
      "contig1": 1,
      "contig2": 2,
      "gapSize": 5,
      "contig1Reversed": false,
      "contig2Reversed": false,
      "weight": 4,
      "stdDev": 1.0
    }
  ]
}
```

## References

- Huson, Reinert & Myers (2002) J ACM 49:603, section 2.3 (transitive reduction, C = 3, at most 5 mate-edges).
- [scaffold_contigs](scaffold_contigs.md)
- [bundle_mate_edges](bundle_mate_edges.md)
