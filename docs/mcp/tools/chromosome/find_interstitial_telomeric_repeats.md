# find_interstitial_telomeric_repeats

Find telomeric repeat arrays away from the chromosome ends.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_interstitial_telomeric_repeats` |
| **Method ID** | `ChromosomeAnalyzer.FindInterstitialTelomericRepeats` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Arrays of the telomere repeat on either strand, with at least `minRepeats` exact units. K-mers are scored as in `analyze_telomeres` (+1 for a
rotation of the unit, -`penalty` otherwise), and the arrays are the maximal scoring segments of these scores (Ruzzo & Tompa 1999). Arrays that
overlap the telomeres at the sequence ends are left out. See [Telomere_Analysis.md](../../../algorithms/Chromosome_Analysis/Telomere_Analysis.md).

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.InterstitialTelomeres.cs#L43](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.InterstitialTelomeres.cs#L43)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Sequence (not empty). |
| `telomereRepeat` | string | No | Repeat unit as it reads at the 3' end, A/C/G/T (default `TTAGGG`). |
| `minRepeats` | integer | No | Minimum number of exact units (default 4). |
| `penalty` | integer | No | Score penalty of a k-mer that is not the repeat (default 1). |
| `variantRepeats` | string[] | No | Variants that count as the repeat, same length and orientation, e.g. `TCAGGG` (default none). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] | `{ start, end, strand, repeatCount, purity, length }`: 0-based, `end` exclusive; `strand` is `-` when the array reads as the reverse complement; `repeatCount` counts exact units; `purity` is the fraction of k-mers that belong to the repeat or a variant. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Repeat unit or variant is not A/C/G/T, or the lengths differ |
| 1003 | minRepeats or penalty below 1 |

## Example

One array on each strand:

```json
{"sequence": "CCCCCCCCCCCCCCCCCCCCTTAGGGTTAGGGTTAGGGTTAGGGCCCCCCCCCCCCCCCCCCCCCCCTAACCCTAACCCTAACCCTAACCCTAAGGGGGGGGGGGGGGGGGGGG"}
```

**Response:**
```json
{
  "items": [
    {"start": 20, "end": 44, "strand": "+", "repeatCount": 4, "purity": 1, "length": 24},
    {"start": 64, "end": 94, "strand": "-", "repeatCount": 5, "purity": 1, "length": 30}
  ]
}
```

## References

- [ChromosomeAnalyzer.FindInterstitialTelomericRepeats](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.InterstitialTelomeres.cs#L43)
- [Telomere_Analysis.md](../../../algorithms/Chromosome_Analysis/Telomere_Analysis.md)
