# bundle_mate_edges

Edge bundling of Huson, Reinert & Myers 2002 (section 2.2) for the mate-edges between the same two contig ends: repeatedly take a median-length edge e (lower median for an even count), bundle every remaining edge within 3 sigma(e) of l(e) with it; bundle length = sum(l/sigma^2)/sum(1/sigma^2), sigma = 1/sqrt(sum(1/sigma^2)), weight = sum of weights. Use mateEdgeLength-style per-pair lengths l(e) = m - (l(B) - p1(f)) - p1(g) as input; a bundle's length rounded and its weight are the gapSize and weight of a scaffold_contigs link.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bundle_mate_edges` |
| **Method ID** | `SequenceAssembler.BundleMateEdges` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Edge bundling of Huson, Reinert & Myers 2002 (section 2.2) for the mate-edges between the same two contig ends: repeatedly take a median-length edge e (lower median for an even count), bundle every remaining edge within 3 sigma(e) of l(e) with it; bundle length = sum(l/sigma^2)/sum(1/sigma^2), sigma = 1/sqrt(sum(1/sigma^2)), weight = sum of weights. Use mateEdgeLength-style per-pair lengths l(e) = m - (l(B) - p1(f)) - p1(g) as input; a bundle's length rounded and its weight are the gapSize and weight of a scaffold_contigs link.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L2156](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L2156)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `edges` | array<object> | Yes | Mate-edges {length, stdDev (> 0), weight? (>= 1, default 1)}. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `bundles` | array<object> | Bundles `{length, stdDev, weight}` in the order they are formed: length = sum(l/sigma^2)/sum(1/sigma^2), stdDev = 1/sqrt(sum(1/sigma^2)), weight = sum of weights. |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: edges is null |
| — | ArgumentOutOfRangeException: a non-finite length, stdDev <= 0 or weight < 1 |

## Examples

### Example 1

**Tool Call:**
```json
{
  "tool": "bundle_mate_edges",
  "arguments": {
    "edges": [
      {
        "length": 100,
        "stdDev": 10
      },
      {
        "length": 105,
        "stdDev": 10
      },
      {
        "length": 200,
        "stdDev": 10
      },
      {
        "length": 98,
        "stdDev": 20,
        "weight": 2
      }
    ]
  }
}
```

**Response:**
```json
{
  "bundles": [
    {
      "length": 102.0,
      "stdDev": 6.666666666666667,
      "weight": 4
    },
    {
      "length": 200.0,
      "stdDev": 10.0,
      "weight": 1
    }
  ]
}
```
