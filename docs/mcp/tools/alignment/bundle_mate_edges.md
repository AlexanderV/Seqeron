# bundle_mate_edges

Edge bundling of Huson, Reinert & Myers 2002 (section 2.2): mate-edges between the same two contig ends whose lengths agree within 3 sigma are combined into one edge by inverse-variance weighting.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bundle_mate_edges` |
| **Method ID** | `SequenceAssembler.BundleMateEdges` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Edge bundling of Huson, Reinert & Myers 2002 (section 2.2): mate-edges between the same two contig ends whose lengths agree within 3 sigma are combined into one edge by inverse-variance weighting.

Procedure (verbatim from the paper): greedily choose a median-length mate-edge e of the remaining set, bundle all edges within 3 sigma(e) of l(e) with it, repeat on the rest. The paper does not say which middle edge is the median for an even count; the lower one is taken (stable on input order). A bundle's length rounded to an integer and its weight are the `gapSize` and `weight` of a `scaffold_contigs` link.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1884](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1884)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `edges` | array<object> | Yes | Mate-edges `{length, stdDev (> 0), weight? (>= 1, default 1)}`; `length` per pair is l(e) = m - (l(B) - p1(f)) - p1(g) (section 2.1). |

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
