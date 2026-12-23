# detect_higher_order_repeat

Dominant higher-order repeat (HOR) of an alpha-satellite array.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `detect_higher_order_repeat` |
| **Method ID** | `ChromosomeAnalyzer.DetectHigherOrderRepeat` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The unit is the most frequent distance, in monomers, from a monomer to its next copy of at least 95 % identity. With the default `monomerLength`
alpha satellite is cut at its real monomer boundaries; a sequence that is not alpha satellite, or any other length, is cut into pieces of that length.
`periodSupport` tells how many monomers agree with the unit. Arrays with repeats inside the unit or with several HORs: `annotate_higher_order_repeats`.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.AlphaSatellite.cs#L399](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs#L399)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Sequence (not empty). |
| `monomerLength` | integer | No | Monomer length in bp (default 171). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `hasHigherOrderStructure` | boolean | A unit of at least two monomers was found. |
| `monomersPerUnit` | integer | Monomers per unit. |
| `horUnitLengthBp` | integer | Length of the unit in bp. |
| `horCopyNumber` | integer | Complete units that fit in the array. |
| `monomerCount` | integer | Monomers of the array. |
| `meanInterHorIdentity` | number \| "NaN" | Mean percent identity of monomers one unit apart; `"NaN"` without a pair. |
| `meanIntraHorIdentity` | number \| "NaN" | Mean percent identity of the different monomers of a unit; `"NaN"` without a pair. |
| `periodSupport` | number | Fraction (0-1) of monomers whose next copy is one unit away. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | monomerLength must be positive |

## Example

Three units of two 20-bp monomers:

```json
{
  "sequence": "GATTACAGGCATCTTAGCCACCTGAGTTCAAGCGATACTGGATTACAGGCATCTTAGCCACCTGAGTTCAAGCGATACTGGATTACAGGCATCTTAGCCACCTGAGTTCAAGCGATACTG",
  "monomerLength": 20
}
```

**Response:**
```json
{
  "hasHigherOrderStructure": true,
  "monomersPerUnit": 2,
  "horUnitLengthBp": 40,
  "horCopyNumber": 3,
  "monomerCount": 6,
  "meanInterHorIdentity": 100,
  "meanIntraHorIdentity": 50,
  "periodSupport": 1
}
```

## References

- [ChromosomeAnalyzer.DetectHigherOrderRepeat](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs#L399)
- [Centromere_Analysis.md](../../../algorithms/Chromosome_Analysis/Centromere_Analysis.md)
