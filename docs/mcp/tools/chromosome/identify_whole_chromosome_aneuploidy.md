# identify_whole_chromosome_aneuploidy

Identify whole-chromosome aneuploidies from per-bin copy-number states.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `identify_whole_chromosome_aneuploidy` |
| **Method ID** | `ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

For each chromosome, finds the dominant per-bin copy number. If it covers at least `minFraction` of the
bins and differs from the expected copy number, the chromosome is reported with the term for its absolute
count (0 Nullisomy, 1 Monosomy, 2 Disomy, 3 Trisomy, 4 Tetrasomy, 5 Pentasomy, above that
"Polysomy (N copies)"). Two copy numbers that tie for the largest share give no call.

The expected number is 2 unless `expectedPloidyLevel` or `expectedCopyNumbers` says otherwise. Pass
`{"chrX":1,"chrY":1}` for a male and `{"chrY":0}` for a female; without it a normal male X is reported as
Monosomy.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.cs#L917](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L917)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `copyNumberStates` | array | Yes | Per-bin copy-number states of equal width (from `detect_aneuploidy`). |
| `minFraction` | number | No | Minimum dominant fraction in `(0, 1]` (default 0.8). |
| `expectedPloidyLevel` | integer | No | Normal copies of a chromosome (default 2). |
| `expectedCopyNumbers` | object | No | Normal copies of chromosomes that differ (names matched exactly). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ chromosome, copyNumber, type }`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Copy-number states cannot be null |
| 1002 | Minimum fraction must be in (0, 1] |
| 1003 | Expected ploidy level must be positive; copy numbers cannot be negative |

## Example

Three bins all at copy number 3 → `{ chromosome: "chr1", copyNumber: 3, type: "Trisomy" }`.

## References

- [ChromosomeAnalyzer.IdentifyWholeChromosomeAneuploidy](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L917)
- [detect_aneuploidy](detect_aneuploidy.md)
- [identify_arm_level_aneuploidy](identify_arm_level_aneuploidy.md)
