# find_heterochromatin_regions

Find the DNA of constitutive heterochromatin and name each region by its repeat.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_heterochromatin_regions` |
| **Method ID** | `ChromosomeAnalyzer.FindHeterochromatinRegions` |
| **Version** | 2.0.0 |
| **Stability** | Stable |

## Description

Splits the sequence into copies of the known human satellites (alpha, 1A, 1B, 2, 3, beta, gamma and other centromeric satellites) on either
strand, joins copies of one class into regions, and adds telomeric repeats at the sequence ends. The position on the chromosome is not used.
With `minUnclassifiedLength` long tandem arrays of unknown families are reported too; use it for other species. See
[Heterochromatin_Regions.md](../../../algorithms/Chromosome_Analysis/Heterochromatin_Regions.md) for definition, accuracy and limits.

Time grows with the length: 4 to 7 minutes for 100 to 150 Mb on 4 cores.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.Heterochromatin.cs#L126](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Heterochromatin.cs#L126)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | DNA sequence. |
| `minRepeatLength` | integer | No | Minimum bases inside repeat copies of a region (default 2000). |
| `maxGap` | integer | No | Largest distance in bp between neighbouring copies of a region (default 5000). |
| `minUnclassifiedLength` | integer | No | Also report tandem arrays of unknown families of at least this length. Omitted: not searched. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ start, end, type, repeatLength }`; 0-based, `end` exclusive. `type`: `AlphaSatellite`, `HumanSatellite1A`, `HumanSatellite1B`, `HumanSatellite2`, `HumanSatellite3`, `BetaSatellite`, `GammaSatellite`, `OtherCentromericSatellite`, `Telomere`, `UnclassifiedTandemRepeat`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Minimum length must be positive, gap must not be negative |

## Example

680 copies of `CATTC` → one `HumanSatellite3` region at 0-3400 with `repeatLength` 3400.

## References

- [ChromosomeAnalyzer.FindHeterochromatinRegions](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Heterochromatin.cs#L126)
