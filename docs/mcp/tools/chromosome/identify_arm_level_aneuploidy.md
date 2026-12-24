# identify_arm_level_aneuploidy

Gains and losses of chromosome arms and whole chromosomes, complete or partial.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `identify_arm_level_aneuploidy` |
| **Method ID** | `ChromosomeAnalyzer.IdentifyArmLevelAneuploidy` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Arm-calling rule of Taylor et al. 2018 (Cancer Cell 33:676). In every region (p arm, q arm, whole chromosome) states above
the expected copy number are joined to the longest segment with at most `maxInterruption` of its length unaltered, and the
same for states below it. A segment of at least `armFraction` of the region is a `Gain` or `Loss`, one of at least
`partialFraction` a `PartialGain` or `PartialLoss`; smaller ones are not reported.

Lengths count only bases with a state, so assembly gaps change nothing. The paper also averages over clusters of tumours,
which one sample does not have; 95.7 % of its published arm calls are the same without that step.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.ArmLevelAneuploidy.cs#L58](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.ArmLevelAneuploidy.cs#L58)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `copyNumberStates` | array | Yes | Copy-number states of bins or segments that do not overlap (from `detect_aneuploidy`). |
| `centromeres` | object | No | `{ start, end }` per chromosome, 0-based, end exclusive (UCSC `cytoBand`, `acen`). A chromosome without one is assessed as a whole only. |
| `expectedPloidyLevel` | integer | No | Ploidy of the sample, rounded (default 2). |
| `expectedCopyNumbers` | object | No | Normal copies of chromosomes that differ, e.g. `{"chrX":1,"chrY":1}` for a male. |
| `armFraction` | number | No | Smallest fraction of a complete gain or loss (default 0.8). |
| `partialFraction` | number | No | Smallest fraction of a partial one (default 0.2). |
| `maxInterruption` | number | No | Largest unaltered share of a joined segment (default 0.2). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ chromosome, region, type, start, end, copyNumber, fraction }`. `region`: `p`, `q` or `whole`; `copyNumber`: that of most altered bases; `fraction`: segment / region. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Copy-number states cannot be null |
| 1002 | Invalid or overlapping state |
| 1003 | A fraction, the ploidy, an expected copy number or a centromere is out of range |

## Example

Isochromosome 17q, one copy of the p arm and three of the q arm → `p Loss`, `q Gain`, `whole PartialGain`, `whole PartialLoss`.

## References

- [ChromosomeAnalyzer.IdentifyArmLevelAneuploidy](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.ArmLevelAneuploidy.cs#L58)
- [detect_aneuploidy](detect_aneuploidy.md)
- [identify_whole_chromosome_aneuploidy](identify_whole_chromosome_aneuploidy.md)
