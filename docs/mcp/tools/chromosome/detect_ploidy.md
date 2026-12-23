# detect_ploidy

Detect ploidy level from read depths calibrated to a known diploid depth.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `detect_ploidy` |
| **Method ID** | `ChromosomeAnalyzer.DetectPloidy` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Takes the median of the depths, forms `ratio = median / expectedDiploidDepth`, and reports
`ploidy = round(ratio * 2)` (half-to-even) clamped to `[1, maxPloidy]`. `unroundedPloidy` is
`ratio * 2` itself: far from `ploidyLevel` the depth fits no integer ploidy or was clamped.
The depths must keep the scale of `expectedDiploidDepth`; depths normalized by their own mean always give 2
(the C# method `ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth` handles uncalibrated profiles). An empty depth list yields ploidy 2 with
`unroundedPloidy` null.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.cs#L346](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L346)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `normalizedDepths` | number[] | Yes | Read depths (finite, >= 0) on the scale of `expectedDiploidDepth`. |
| `expectedDiploidDepth` | number | No | Depth expected for a diploid locus (default 1.0, > 0). |
| `maxPloidy` | integer | No | Upper limit of the reported ploidy (default 8, >= 1). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ploidyLevel` | integer | Detected ploidy, `[1, maxPloidy]`. |
| `unroundedPloidy` | number or null | `2 * median / expectedDiploidDepth`; null for empty input. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Normalized depths cannot be null |
| 1002 | Expected diploid depth must be positive |
| 1003 | Maximum ploidy must be positive |
| 1004 | Depths must be finite and non-negative |

## Example

Depths `[1.0, 1.0, 1.0]` with `expectedDiploidDepth = 1.0` → `{ "ploidyLevel": 2, "unroundedPloidy": 2.0 }`.
Depths `[2.0, 2.0, 2.0]` → `{ "ploidyLevel": 4, "unroundedPloidy": 4.0 }`.

## References

- [ChromosomeAnalyzer.DetectPloidy](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L346)
