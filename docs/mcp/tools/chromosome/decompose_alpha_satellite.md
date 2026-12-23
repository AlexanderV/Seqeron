# decompose_alpha_satellite

Split an alpha-satellite array into monomers and name the closest reference of each.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `decompose_alpha_satellite` |
| **Method ID** | `ChromosomeAnalyzer.DecomposeAlphaSatellite` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

String decomposition (Dvorkina et al. 2020, Bioinformatics 36:i93): the concatenation of reference monomers, on either strand, that aligns best to
the sequence (match +1; mismatch, insertion and deletion -1). The bundled reference holds the human class consensus monomers of the suprachromosomal
families. With `minIdentityPercent = 0` the monomers tile the whole sequence. Memory and time grow with the length of the sequence.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.AlphaSatellite.cs#L222](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs#L222)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Sequence (not empty). |
| `minIdentityPercent` | number | No | Monomers less identical to their reference are left out (default 65). |
| `reference` | object[] | No | `{ name, sequence, boxType, family }`: reference monomers instead of the 37 bundled human ones. `boxType` is `A`, `B` or `None`; `family` (default `Unknown`) is `Sf1` ... `Sf17`, `Sf01`, `Sf02`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] | `{ start, end, isReverseStrand, reference, boxType, family, identity }`: monomer (0-based, `end` exclusive), closest reference consensus and percent identity to it. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | minIdentityPercent out of range |
| 1003 | Reference is empty, or a box type or family is unknown |

## Example

A custom 5-bp monomer:

```json
{"sequence": "AACGTACGTT", "minIdentityPercent": 0, "reference": [{"name": "X", "sequence": "ACGTT", "boxType": "A"}]}
```

**Response:**
```json
{
  "items": [
    {"start": 0, "end": 5, "isReverseStrand": true, "reference": "X", "boxType": "A", "family": "Unknown", "identity": 100},
    {"start": 5, "end": 10, "isReverseStrand": false, "reference": "X", "boxType": "A", "family": "Unknown", "identity": 100}
  ]
}
```

The first copy lies on the reverse strand.

## References

- [ChromosomeAnalyzer.DecomposeAlphaSatellite](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs#L222)
- [Centromere_Analysis.md](../../../algorithms/Chromosome_Analysis/Centromere_Analysis.md)
