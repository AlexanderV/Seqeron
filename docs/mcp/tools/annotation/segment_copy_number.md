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

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `probes` | array | Yes | Probes `{ chromosome, position, logRatio, baf }` |
| `changeThreshold` | number | No | Deprecated, ignored (old threshold heuristic) |
| `minProbes` | integer | No | Deprecated, ignored (old threshold heuristic) |
| `alpha` | number | No | Significance level for a change point (default 0.01) |
| `permutations` | integer | No | Number of permutations (default 10000) |
| `minWidth` | integer | No | Minimum probes of a changed segment, 2..5 (default 2) |
| `undoSplits` | string | No | `none` (default), `prune`, `sdundo` |
| `smoothOutliers` | boolean | No | DNAcopy `smooth.CNA` first (default false) |
| `seed` | integer | No | R `set.seed` value (default 677613, i.e. 0xA5EED as CNVkit) |
| `weights` | array | No | Positive weight per probe (weighted CBS) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `segments[]` | object | Segments (span, logRatio, copyNumber, bAlleleFrequency, probeCount) |

## Errors

| Code | Message |
|------|---------|
| 1001 | probes cannot be null |
| 1002 | invalid alpha/permutations/minWidth, unknown undoSplits, or weights not matching the probes |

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
