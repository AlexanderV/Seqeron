# estimate_ploidy_from_segmented_depth

Estimate ploidy and integer copy numbers from a read-depth profile without a diploid reference depth.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `estimate_ploidy_from_segmented_depth` |
| **Method ID** | `ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The sum-of-squares method of Ginkgo (Garvin et al. 2015, Nat Methods 12:1058): the profile is divided by its mean and multiplied by every
candidate from `minPloidy` to `maxPloidy`; the candidate that brings all bins closest to integers wins, the lowest one on a tie.

The genome must hold more than one copy-number state: a flat profile fits every integer and gives the lowest candidate. With
`priorPloidy` (e.g. from flow cytometry) only candidates closer than 0.4 to it are tried. When the depth of a diploid genome is known, use
`detect_ploidy`.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.cs#L412](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L412)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segmentedDepths` | number[] | Yes | Depth of every equal-sized bin, set to the median of its segment. Finite, not negative, not all 0. |
| `minPloidy` | number | No | Smallest candidate (default 1.5). |
| `maxPloidy` | number | No | Largest candidate (default 6). |
| `step` | number | No | Step between the candidates (default 0.05). |
| `priorPloidy` | number | No | Independent ploidy estimate (default none). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ploidy` | number | Mean copy number of the genome. |
| `sumOfSquares` | number | Sum of squared distances of the scaled depths to the nearest integers. |
| `copyNumbers` | integer[] | Copy number of every bin. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Depths are empty, all zero, negative or not finite |
| 1002 | minPloidy, maxPloidy or step out of range |
| 1003 | No candidate is close to priorPloidy |

## Example

Diploid genome with a gain and a loss:

```json
{"segmentedDepths": [1, 1, 1, 1.5, 0.5]}
```

**Response:**
```json
{"ploidy": 2, "sumOfSquares": 0, "copyNumbers": [2, 2, 2, 3, 1]}
```

The mean is 1, so the multiplier 2 gives the copy numbers 2, 2, 2, 3, 1.

## References

- [ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L412)
- [Aneuploidy_Detection.md](../../../algorithms/Chromosome_Analysis/Aneuploidy_Detection.md)
