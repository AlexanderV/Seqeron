# find_higher_order_repeat_copies

Split an array into the copies of a higher-order repeat and show the variants.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_higher_order_repeat_copies` |
| **Method ID** | `ChromosomeAnalyzer.FindHigherOrderRepeatCopies` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Takes the output of `annotate_higher_order_repeats`. Every copy is aligned to the canonical unit (Gluncic et al. 2024, Int J Mol Sci 25:4395); the
array is cut at the phase with the most canonical copies. In `unitPositions` a skipped position is a deleted monomer, a step back a tandem
duplication, and 0 a monomer whose type is not in the unit.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.HigherOrderRepeats.cs#L414](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.HigherOrderRepeats.cs#L414)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `monomers` | object[] | Yes | `{ start, end }` of every monomer, in array order. Other fields of the annotation are ignored. |
| `monomerTypes` | integer[] | Yes | Type of every monomer. |
| `canonicalUnit` | integer[] | Yes | `canonicalUnit` of the repeat. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] | `{ firstMonomer, start, end, monomerTypes, unitPositions, isCanonical }`: index of the first monomer; 0-based span, `end` exclusive; 1-based position in the unit of every monomer; true when the copy has every monomer once and in order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | An input is null |
| 1002 | Every monomer needs a type |
| 1003 | canonicalUnit is empty |

## Example

Third copy without its second monomer:

```json
{
  "monomers": [
    {"start": 0, "end": 20},
    {"start": 20, "end": 40},
    {"start": 40, "end": 60},
    {"start": 60, "end": 80},
    {"start": 80, "end": 100},
    {"start": 100, "end": 120},
    {"start": 120, "end": 140},
    {"start": 140, "end": 160},
    {"start": 160, "end": 180},
    {"start": 180, "end": 200}
  ],
  "monomerTypes": [1, 2, 3, 1, 2, 3, 1, 3, 1, 2],
  "canonicalUnit": [1, 2, 3]
}
```

**Response:**
```json
{
  "items": [
    {"firstMonomer": 0, "start": 0, "end": 60, "monomerTypes": [1, 2, 3], "unitPositions": [1, 2, 3], "isCanonical": true},
    {"firstMonomer": 3, "start": 60, "end": 120, "monomerTypes": [1, 2, 3], "unitPositions": [1, 2, 3], "isCanonical": true},
    {"firstMonomer": 6, "start": 120, "end": 160, "monomerTypes": [1, 3], "unitPositions": [1, 3], "isCanonical": false},
    {"firstMonomer": 8, "start": 160, "end": 200, "monomerTypes": [1, 2], "unitPositions": [1, 2], "isCanonical": false}
  ]
}
```

The array ends inside the last copy.

## References

- [ChromosomeAnalyzer.FindHigherOrderRepeatCopies](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.HigherOrderRepeats.cs#L414)
- [Centromere_Analysis.md](../../../algorithms/Chromosome_Analysis/Centromere_Analysis.md)
