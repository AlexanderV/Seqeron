# predict_g_bands

Predict the G-band pattern of a chromosome from local versus regional GC content.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `predict_g_bands` |
| **Method ID** | `ChromosomeAnalyzer.PredictGBands` |
| **Version** | 2.0.0 |
| **Stability** | Stable |

## Description

A position is Giemsa-dark when the GC content of the local window around it is lower than that of the regional window (Niimura & Gojobori
2002, PNAS 99:797). The arms on both sides of the given centromere are stained separately. Dark bands get the intensity (`gpos100` to
`gpos25`) whose published mean GC content is closest to theirs. Bands are numbered from the centromere outwards; the numbers are not ISCN
band designations. On GRCh38 71.8 % of the sequence gets the dark/light call of the UCSC ideogram (50 % by chance). See
[G_Band_Prediction.md](../../../algorithms/Chromosome_Analysis/G_Band_Prediction.md).

The default windows need megabases of sequence. Where both windows hold the whole arm nothing is called.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.CytogeneticBands.cs#L72](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.CytogeneticBands.cs#L72)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomeName` | string | Yes | Chromosome name, used in the band names. |
| `sequence` | string | Yes | Chromosome sequence, short-arm end first. |
| `centromereStart` | integer | No | 0-based start of the centromere. Omitted: one arm, bands without names. |
| `centromereEnd` | integer | No | 0-based end, exclusive. Omitted: a point at the start. |
| `localWindow` | integer | No | Local window in bp (default 2,500,000). |
| `regionalWindow` | integer | No | Regional window in bp, longer than the local one (default 9,300,000). |
| `step` | integer | No | Step in bp, at most the local window (default 10,000). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ chromosome, start, end, name, stain, gcContent }`; 0-based, `end` exclusive. `gcContent` is `"NaN"` for a centromere without A/C/G/T. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Chromosome name cannot be null or empty |
| 1003 | Window, step or centromere out of range |
| 1004 | A centromere end needs a centromere start |

## Example

`"ATATATATATGCGCGCGCGCNNNNGCGCGCGCGCATATATATAT"` with `centromereStart = 20`, `centromereEnd = 24`, `localWindow = 4`,
`regionalWindow = 12`, `step = 2`: `1p3` gneg 0-4, `1p2` gpos100 4-10, `1p1` gneg 10-20, `1cen` acen 20-24, `1q1` gneg 24-34, `1q2` gpos100
34-40, `1q3` gneg 40-44. At the outer ends both windows hold only A and T, so there is no contrast.

## References

- [ChromosomeAnalyzer.PredictGBands](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.CytogeneticBands.cs#L72)
