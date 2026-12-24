# detect_rearrangements

Detect chromosomal rearrangements from synteny blocks.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `detect_rearrangements` |
| **Method ID** | `ChromosomeAnalyzer.DetectRearrangements` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Classifies synteny blocks (typically from `find_synteny_blocks`) with the model of SyRI (Goel et al. 2019):
the best collinear path of forward blocks between homologous chromosomes is syntenic, the other blocks are
rearranged. One event per rearranged region:

| Type | Meaning | `position1` / `position2` |
|------|---------|---------------------------|
| Inversion | Reversed segment in place | Start / end on `chromosome1` |
| Translocation | Segment at another place, also on the same chromosome | Start / start on `chromosome2` |
| Duplication | One of the two regions is used by another block too; the description tells whether the copy is extra or missing in genome 2 | Start / start on `chromosome2` |
| Deletion | Distance in genome 1 more than `gapAsymmetryRatio` times that in genome 2, or a tandem copy lost | Start / end on `chromosome1` |
| Insertion | Distance in genome 2 more than `gapAsymmetryRatio` times that in genome 1 | Site / start on `chromosome2` |
| DivergedRegion | Any other distance in both genomes; only with `reportDivergedRegions` | Site / site on `chromosome2` |

Neighbouring blocks that moved or were copied together are merged into one event. Where candidates overlap, the set that
explains the most sequence is reported.

Pass the blocks of all chromosomes together, because homologous chromosomes are paired by shared length
unless the names are the same in both genomes.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.Rearrangements.cs#L58](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Rearrangements.cs#L58)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `syntenyBlocks` | array | Yes | Synteny blocks (from `find_synteny_blocks`). Empty → no rearrangements. |
| `gapAsymmetryRatio` | number | No | See Deletion and Insertion; default 2, at least 1; use 5-7 for genomes of very different size. `1e300` gives SyRI's rule: only when the other distance is zero. |
| `reportDivergedRegions` | boolean | No | Report `DivergedRegion` events; default false. |
| `maxMergeDistance` | integer | No | Distance in bp from which blocks are not merged; default 500000. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ type, chromosome1, position1, chromosome2?, position2?, size?, description? }`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Synteny blocks cannot be null |
| 1002 | A block ends before it starts, its strand is not `+` or `-`, or its identity is negative or infinite |
| 1003 | `gapAsymmetryRatio` is below 1 or `maxMergeDistance` is negative |

## Example

A single collinear forward block → `{ "items": [] }`.
`chr1:1000-50000 → chrA:1000-50000 (+)` and `chr1:60000-100000 → chrA:60000-100000 (-)` → one `Inversion`,
`position1 = 60000`, `position2 = 100000`, `size = 40000`.

## References

- [ChromosomeAnalyzer.DetectRearrangements](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Rearrangements.cs#L58)
- [find_synteny_blocks](find_synteny_blocks.md)
