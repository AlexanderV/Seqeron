# annotate_higher_order_repeats

Find every higher-order repeat (HOR) of an alpha-satellite array.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `annotate_higher_order_repeats` |
| **Method ID** | `ChromosomeAnalyzer.AnnotateHigherOrderRepeats` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Hierarchical tandem repeat mining (Gao et al. 2023, Genome Biol 24:58). The array is split into monomers, near-identical monomers get the same type,
and tandem repeats of type sequences are found from short to long, each replaced by one copy, so that a repeat inside some units does not hide the HOR.
Without `typeSimilarityPercent` the thresholds 94, 94.5, ... 99.5 are tried and the one with the largest coverage is kept. Types are numbered from 1
in the order of appearance.

Monomers are cut where the template published with that method starts (`AATCTGCAAG...`), so their coordinates differ from
`decompose_alpha_satellite`. With `reference` they are cut where its sequences start.

Pass `monomers`, `monomerTypes` and the `canonicalUnit` of a repeat to `find_higher_order_repeat_copies` to see the copies.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.HigherOrderRepeats.cs#L123](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.HigherOrderRepeats.cs#L123)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Sequence (not empty). |
| `typeSimilarityPercent` | number | No | Similarity above which monomers are linked to one type (default: chosen from the data). |
| `maxUnitMonomers` | integer | No | Longest unit in monomers, nested repeats counted once (default 40). |
| `reference` | object[] | No | `{ name, sequence, boxType, family }`: reference monomers instead of the 37 bundled human ones. `boxType` is `A`, `B` or `None`; `family` (default `Unknown`) is `Sf1` ... `Sf17`, `Sf01`, `Sf02`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `monomers` | object[] | `{ start, end, isReverseStrand, reference, boxType, family, identity }`: monomer (0-based, `end` exclusive), closest reference consensus and percent identity to it. |
| `monomerTypes` | integer[] | Type of every monomer. |
| `typeSimilarityPercent` | number \| "NaN" | Threshold used; `"NaN"` when the sequence has no monomers. |
| `repeats` | object[] | `{ unit, repeatCount, coverage, score, regions, canonicalUnit, isCascading }`, best score first. `unit`: types of the unit, a repeat inside it written once; `coverage`: fraction of the monomers in the HOR; `score`: coverage reduced by nested repeats (eq. 2-4); `regions`: `{ firstMonomer, monomerCount, repeatCount }`; `canonicalUnit`: the most frequent copy in full; `isCascading`: a type recurs in it. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | typeSimilarityPercent or maxUnitMonomers out of range |
| 1003 | Reference is empty, or a box type or family is unknown |

## Example

Three units of three 20-bp monomers:

```json
{
  "sequence": "GATTACAGGCATCTTAGCCACCTGAGTTCAAGCGATACTGTGACCGTAAGTCTCGGATTCGATTACAGGCATCTTAGCCACCTGAGTTCAAGCGATACTGTGACCGTAAGTCTCGGATTCGATTACAGGCATCTTAGCCACCTGAGTTCAAGCGATACTGTGACCGTAAGTCTCGGATTC",
  "reference": [
    {"name": "A", "sequence": "GATTACAGGCATCTTAGCCA", "boxType": "None"},
    {"name": "B", "sequence": "CCTGAGTTCAAGCGATACTG", "boxType": "None"},
    {"name": "C", "sequence": "TGACCGTAAGTCTCGGATTC", "boxType": "None"}
  ]
}
```

**Response:**
```json
{
  "monomers": [
    {"start": 0, "end": 20, "isReverseStrand": false, "reference": "A", "boxType": "None", "family": "Unknown", "identity": 100},
    {"start": 20, "end": 40, "isReverseStrand": false, "reference": "B", "boxType": "None", "family": "Unknown", "identity": 100},
    {"start": 40, "end": 60, "isReverseStrand": false, "reference": "C", "boxType": "None", "family": "Unknown", "identity": 100},
    {"start": 60, "end": 80, "isReverseStrand": false, "reference": "A", "boxType": "None", "family": "Unknown", "identity": 100},
    {"start": 80, "end": 100, "isReverseStrand": false, "reference": "B", "boxType": "None", "family": "Unknown", "identity": 100},
    {"start": 100, "end": 120, "isReverseStrand": false, "reference": "C", "boxType": "None", "family": "Unknown", "identity": 100},
    {"start": 120, "end": 140, "isReverseStrand": false, "reference": "A", "boxType": "None", "family": "Unknown", "identity": 100},
    {"start": 140, "end": 160, "isReverseStrand": false, "reference": "B", "boxType": "None", "family": "Unknown", "identity": 100},
    {"start": 160, "end": 180, "isReverseStrand": false, "reference": "C", "boxType": "None", "family": "Unknown", "identity": 100}
  ],
  "monomerTypes": [1, 2, 3, 1, 2, 3, 1, 2, 3],
  "typeSimilarityPercent": 94,
  "repeats": [
    {
      "unit": [1, 2, 3],
      "repeatCount": 3,
      "coverage": 1,
      "score": 1,
      "regions": [{"firstMonomer": 0, "monomerCount": 9, "repeatCount": 3}],
      "canonicalUnit": [1, 2, 3],
      "isCascading": false
    }
  ]
}
```

## References

- [ChromosomeAnalyzer.AnnotateHigherOrderRepeats](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.HigherOrderRepeats.cs#L123)
- [Centromere_Analysis.md](../../../algorithms/Chromosome_Analysis/Centromere_Analysis.md)
