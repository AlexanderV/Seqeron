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
`ploidy = round(ratio * 2)` (half-to-even) clamped to `[1, maxPloidy]`. Confidence is
`1 - 2 * |ratio * 2 - ploidy|` (clamped at 0): a distance-to-integer score, not a probability.
The depths must keep the scale of `expectedDiploidDepth`; depths normalized by their own mean always give 2
(the C# method `ChromosomeAnalyzer.EstimatePloidyFromSegmentedDepth` handles uncalibrated profiles). An empty depth list yields ploidy 2 with
confidence 0.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.cs#L441](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L441)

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
| `confidence` | number | Distance-to-integer score, `[0, 1]`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Normalized depths cannot be null |
| 1002 | Expected diploid depth must be positive |
| 1003 | Maximum ploidy must be positive |
| 1004 | Depths must be finite and non-negative |

## Example

Depths `[1.0, 1.0, 1.0]` with `expectedDiploidDepth = 1.0` → `{ "ploidyLevel": 2, "confidence": 1.0 }`.
Depths `[2.0, 2.0, 2.0]` → `{ "ploidyLevel": 4, "confidence": 1.0 }`.

## References

- [ChromosomeAnalyzer.DetectPloidy](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L441)
