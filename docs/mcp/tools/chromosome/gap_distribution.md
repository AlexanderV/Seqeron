# gap_distribution

Summarize a list of gaps.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `gap_distribution` |
| **Method ID** | `GenomeAssemblyAnalyzer.AnalyzeGapDistribution` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Reports the gap count, mean/median/max gap length and per-AGP-component-type counts (`N`/`U`). The median is the sample
median (`numpy.median`: mean of the two central values for an even count). An empty list returns all zeros.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.cs#L782](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L782)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `gaps` | array | Yes | Gaps (typically from `find_gaps`). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `count` | integer | Number of gaps. |
| `meanLength` | number | Mean gap length. |
| `medianLength` | number | Sample median gap length. |
| `maxLength` | integer | Maximum gap length. |
| `agpComponentTypeCounts` | object | Map of AGP component type (`N` specified size, `U` unknown size = length 100) → count. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Gaps cannot be null |

## Example

Gaps of length 5 (`N`) and 100 (`U`) → `count 2, mean 52.5, median 52.5, max 100`.

## References

- [GenomeAssemblyAnalyzer.AnalyzeGapDistribution](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L782)
- [find_gaps](find_gaps.md)
