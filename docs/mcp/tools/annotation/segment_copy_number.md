# segment_copy_number

Segment copy-number probe data with circular binary segmentation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `segment_copy_number` |
| **Method ID** | `StructuralVariantAnalyzer.SegmentCopyNumber` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Circular binary segmentation (CBS; Olshen et al. 2004, Venkatraman & Olshen 2007), a port of DNAcopy 1.88.0
`segment()` (hybrid p-values): the same data, parameters and `seed` give the change points of R
`set.seed(seed); segment(CNA(...))`. Probes are ordered by chromosome and position; non-finite log ratios are
ignored; no segment is dropped. Each segment reports first/last probe position, mean log ratio (weighted when
`weights` are given), copy number `round(2 · 2^log2)`, mirrored-median BAF (CNVkit) and probe count.

The copy number is then called as CNVkit 0.9.14 `call -m clonal` for `ploidy`, `purity` and `sampleSex`
(defaults: pure diploid, chrX / chrY like autosomes, i.e. `round(2 · 2^log2)`). With `purity` < 1 the returned
`logRatio` and `bAlleleFrequency` are rescaled for normal-cell contamination; do not rescale them again.

With `segmentPValues` each segment that is followed by another one on its chromosome carries `changePoint`, the
port of DNAcopy `segments.p()`: `statistic` (`bstat`, maximal binary-segmentation statistic of the two adjacent
segments), `pValue` (`pval`, Siegmund's approximation, approximate; values above 0.1 can have large error) and the
permutation confidence limits `lowerPosition` / `upperPosition` (`lcl` / `ucl`, position of the last probe of the
left segment). The permutations continue the random stream of the segmentation, as `segments.p(segment(...))` after
`set.seed(seed)`. `statistic` / `pValue` are null when undefined (e.g. two or three probes, no variation). The
statistic ignores probe weights, as in DNAcopy.

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `probes` | array | Yes | Probes `{ chromosome, position, logRatio, baf }` |
| `alpha` | number | No | Significance level for a change point (default 0.01) |
| `permutations` | integer | No | Number of permutations (default 10000) |
| `minWidth` | integer | No | Minimum probes of a changed segment, 2..5 (default 2) |
| `undoSplits` | string | No | `none` (default), `prune`, `sdundo` |
| `smoothOutliers` | boolean | No | DNAcopy `smooth.CNA` first (default false) |
| `seed` | integer | No | R `set.seed` value (default 677613, i.e. 0xA5EED as CNVkit) |
| `weights` | array | No | Positive weight per probe (weighted CBS) |
| `ploidy` | number | No | Ploidy of the sample cells, >= 1 (default 2) |
| `purity` | number | No | Tumour cell fraction in (0, 1] (default 1) |
| `sampleSex` | string | No | `female` or `male`; omitted treats chrX / chrY like autosomes |
| `maleReference` | boolean | No | The log2 reference has one X (CNVkit `-y`); requires `sampleSex` |
| `diploidParXGenome` | string | No | `grch37` or `grch38`: pseudo-autosomal regions are diploid; requires `sampleSex` |
| `segmentPValues` | boolean | No | Add `changePoint` (DNAcopy `segments.p`) to the segments (default false) |
| `confidenceAlpha` | number | No | Confidence limits have level 1 - alpha (default 0.05) |
| `searchRange` | integer | No | Change point re-estimated within +/- this many probes (default 100) |
| `confidencePermutations` | integer | No | Permutations of the confidence limits (default 1000) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `segments[]` | object | Segments (span, logRatio, copyNumber, bAlleleFrequency, probeCount, changePoint) |

## Errors

| Code | Message |
|------|---------|
| 1001 | probes cannot be null |
| 1002 | invalid alpha/permutations/minWidth, unknown undoSplits, or weights not matching the probes, or invalid confidenceAlpha / searchRange / confidencePermutations |
| 1003 | ploidy < 1, purity outside (0, 1], unknown sampleSex / PAR build, or a sex option without sampleSex |

## Examples

### Example 1: Diploid plateau

Five probes at log-ratio 0.0 form one segment with copy number 2:

**Response:**
```json
{ "segments": [ { "start": 100, "end": 500, "logRatio": 0.0, "copyNumber": 2, "probeCount": 5 } ] }
```

### Example 2: Short chromosome

A chromosome too short to split is one segment (as DNAcopy):

**Response:**
```json
{ "segments": [ { "start": 100, "end": 100, "logRatio": 0.0, "copyNumber": 2, "probeCount": 1 } ] }
```

## Performance

- **Time Complexity:** data dependent: CBS blocks the maximal-arc search and stops permutations early (Venkatraman & Olshen 2007)
- **Space Complexity:** O(n)

## See Also

- [identify_cnvs](identify_cnvs.md) — turn non-baseline segments into CNVs
