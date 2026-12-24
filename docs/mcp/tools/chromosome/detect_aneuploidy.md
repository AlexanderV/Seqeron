# detect_aneuploidy

Integer copy number per genomic bin from read depth.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `detect_aneuploidy` |
| **Method ID** | `ChromosomeAnalyzer.DetectAneuploidy` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Groups depth samples by chromosome, bins them by `position / binSize`, and for each bin computes
`logRatio = log2(meanDepth / medianDepth)` and `copyNumber = round(ploidy × 2^logRatio)`, capped at
`maxCopyNumber` (`cnvkit call -m clonal`). With `purity` p < 1 the copy number is that of the aberrant
cells: `max(0, (ploidy × 2^logRatio − x × (1 − p)) / p)`, where x is the copy number of the normal cells
(`expectedCopyNumbers`, else `ploidy`). `unroundedCopyNumber` is the
value before rounding and capping.

Zero depth gives copy number 0 and `logRatio` `"-Infinity"` (a JSON string), so leave out positions in
assembly gaps. Correct mappability bias beforehand.

With `binGcContent` the depths are first corrected for GC: ln(depth) is fitted against GC by LOWESS over the bins of all
chromosomes, and each depth is divided by the fitted one and multiplied by the median depth. Give the whole genome: with
one chromosome the curve follows the copy number itself.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.cs#L743](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L743)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `depthData` | array | Yes | `{ chromosome, position, depth }` samples (position ≥ 0; depth finite, ≥ 0). |
| `medianDepth` | number | Yes | Depth of a chromosome with `ploidy` copies, usually the autosomal median depth (> 0). |
| `binSize` | integer | No | Bin size in bp (default 1,000,000, > 0). |
| `ploidy` | integer | No | Copies at `medianDepth` (default 2). |
| `purity` | number | No | Fraction of cells carrying the aberrations, in (0, 1] (default 1). |
| `expectedCopyNumbers` | object | No | Copies in the normal cells where different from `ploidy`, e.g. `{"chrX":1,"chrY":1}` for a male. Used only when `purity` < 1. |
| `maxCopyNumber` | integer | No | Largest reported copy number (default 10). |
| `binGcContent` | object | No | GC fraction (0-1) of every bin per chromosome, bin 0 first, e.g. `{"chr1":[0.41,0.39]}`; `"NaN"` for a bin without bases. Default: no correction. |
| `gcSpan` | number | No | Fraction of the bins in each local fit (default 0.05); must cover at least 10 bins. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ chromosome, start, end, copyNumber, logRatio, unroundedCopyNumber }`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Depth data cannot be null |
| 1002 | Median depth must be positive |
| 1003 | Bin size must be positive |
| 1004 | Positions must be non-negative and depths finite and non-negative |
| 1005 | Ploidy, purity, expected copy numbers or `maxCopyNumber` out of range |
| 1006 | GC fraction missing for an occupied bin or outside [0, 1], or `gcSpan` covers fewer than 10 bins |

## Example

Five positions in bin 0 all at depth 30 with `medianDepth = 30` →
`{ start: 0, end: 999999, copyNumber: 2, logRatio: 0.0, unroundedCopyNumber: 2.0 }`.

Depth 34.5 with `purity = 0.3` (trisomy in 30 % of the cells) → `copyNumber: 3`; without `purity` it is 2.

## References

- [ChromosomeAnalyzer.DetectAneuploidy](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L743)
- [identify_whole_chromosome_aneuploidy](identify_whole_chromosome_aneuploidy.md)
- [identify_arm_level_aneuploidy](identify_arm_level_aneuploidy.md)
