# classify_disorder_flavor

MobiDB-lite disorder flavor of one region.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `classify_disorder_flavor` |
| **Method ID** | `DisorderPredictor.ClassifyRegionFlavorMobiDbLite` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MobiDB-lite 3.0 disorder flavor of a whole region's sequence (Necci 2020; Das & Pappu 2013 charge classes): Polyampholyte, PositivePolyelectrolyte, NegativePolyelectrolyte, CysteineRich, ProlineRich, GlycineRich, Polar or WeaklyCharged.

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L595](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L595)
- Algorithm: [Disordered_Region_Detection.md](../../../algorithms/ProteinPred/Disordered_Region_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `regionSequence` | string | Yes | Amino-acid sequence of the region. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `flavor` | string | Flavor class |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Examples

### Example 1: Basic polyelectrolyte

**Request:**
```json
{"regionSequence": "RKRKRKRK"}
```

**Response:**
```json
{"flavor": "PositivePolyelectrolyte"}
```

## Performance

- **Time Complexity:** O(n)

## See Also

- [disorder_flavor_subregions](disorder_flavor_subregions.md)
- [predict_disorder](predict_disorder.md)
