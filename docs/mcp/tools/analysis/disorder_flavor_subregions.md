# disorder_flavor_subregions

MobiDB-lite disorder-flavor sub-regions.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `disorder_flavor_subregions` |
| **Method ID** | `DisorderPredictor.PredictFlavorSubregionsMobiDbLite` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MobiDB-lite disorder-flavor sub-regions (7-residue window, morphology, runs >= 10; release V3 or V4) inside disordered regions. Without disorderedRegions the TOP-IDP regions of predict_disorder of at least 20 residues (MobiDB-lite's IDR minimum) are used (the MobiDB-lite consensus itself is predict_mobidb_lite_consensus);; wholeSequence annotates every residue. The low-complexity track defaults to SEG (12, 2.2, 2.5).

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L718](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L718)
- Algorithm: [Disordered_Region_Detection.md](../../../algorithms/ProteinPred/Disordered_Region_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `disorderedRegions` | array or null | No | Disordered regions, 0-based inclusive; default: TOP-IDP regions of at least 20 residues. |
| `lowComplexityMask` | array or null | No | Per-residue low-complexity mask, same length as the sequence; default: SEG. |
| `wholeSequence` | boolean | No | Annotate the whole sequence (MobiDB-lite --featuresOutsideIdr); not together with disorderedRegions. (default false) |
| `release` | string | No | MobiDB-lite release whose 7-residue windowing is followed: V4 (4.0 / current main, default) or V3 (3.0). (default V4) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `disorderedRegions` | object[] | Regions that were annotated (0-based inclusive) |
| `subregions` | object[] | Flavor sub-regions (0-based inclusive) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Give either disorderedRegions or wholeSequence, not both |
| 1001 | Region outside the sequence |
| 1001 | Mask length differs from the sequence length |
| 1001 | release must be V3 or V4 |

## Examples

### Example 1: alpha-synuclein, TOP-IDP regions

**Request:**
```json
{"sequence": "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA"}
```

**Response:**
```json
{"disorderedRegions": [{"start": 10, "end": 43}, {"start": 47, "end": 66}, {"start": 94, "end": 139}], "subregions": [{"start": 94, "end": 104, "flavor": "Polyampholyte"}, {"start": 111, "end": 139, "flavor": "NegativePolyelectrolyte"}]}
```

### Example 2: Short gap closed by morphology

**Request:**
```json
{"sequence": "EEEEEEEEEEEEAAAEEEEEEEEEEEE", "wholeSequence": true}
```

**Response:**
```json
{"disorderedRegions": [{"start": 0, "end": 26}], "subregions": [{"start": 0, "end": 26, "flavor": "NegativePolyelectrolyte"}]}
```

## Performance

- **Time Complexity:** O(n)

## See Also

- [classify_disorder_flavor](classify_disorder_flavor.md)
- [predict_disorder](predict_disorder.md)
- [predict_low_complexity_seg](predict_low_complexity_seg.md)
