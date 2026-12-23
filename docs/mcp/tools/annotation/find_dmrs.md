# find_dmrs

Identify differentially methylated regions (DMRs) between two methylation samples.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_dmrs` |
| **Method ID** | `EpigeneticsAnalyzer.FindDMRs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Implements the methylKit DMR pipeline (Akalin et al. 2012) for one sample per group. CpG positions are assigned to
fixed, non-overlapping windows of `windowSize` bp (grid `[k·windowSize, (k+1)·windowSize)`, default 1000). Per sample
the methylated/unmethylated read counts of each window are pooled; a window needs at least `minCpGCount` covered
cytosines in **each** sample and is tested only if it is covered in both. Each window gets a two-sided Fisher's-exact
p-value on the pooled 2×2 table and a q-value over all tested windows (`qValueMethod`: `SLIM`, the methylKit default,
or `BH`). A window is reported when `q < maxQValue` (default 0.01) and its pooled methylation difference
(`C₂/(C₂+T₂) − C₁/(C₁+T₁)`, treatment − control, fraction) exceeds `minDifference` in absolute value (strict `>`,
default 0.25). It is labelled **Hypermethylated** when the treatment is higher than the control (positive
difference) or **Hypomethylated** when lower. SLIM q-values are meaningful for many windows only (with a handful of
windows every q is ≈ 0); use `BH` for small inputs.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L1002](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1002)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sample1` | array | Yes | Control sample methylation sites |
| `sample2` | array | Yes | Treatment sample methylation sites |
| `windowSize` | integer | No | Tiling window width in bp (default 1000) |
| `minDifference` | number | No | Minimum absolute pooled methylation difference (0..1), strict (default 0.25) |
| `minCpGCount` | integer | No | Minimum covered CpGs per sample and window (default 3) |
| `maxQValue` | number | No | q-value cutoff in (0,1], strict (default 0.01) |
| `qValueMethod` | string | No | `SLIM` (default) or `BH` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `regions[].start` | integer | First covered CpG of the window |
| `regions[].end` | integer | Last covered CpG of the window |
| `regions[].meanDifference` | number | Pooled methylation difference C₂/(C₂+T₂) − C₁/(C₁+T₁) (coverage-weighted) |
| `regions[].pValue` | number | Two-sided Fisher's exact test on pooled counts |
| `regions[].qValue` | number | Adjusted p-value over all tested windows |
| `regions[].cpGCount` | integer | Number of distinct covered CpG sites in the window |
| `regions[].annotation` | string | `Hypermethylated` or `Hypomethylated` |

## Errors

| Code | Message |
|------|---------|
| 1001 | sample1 cannot be null |
| 1001 | sample2 cannot be null |
| 1001 | Both samples cannot be empty |
| 1001 | qValueMethod must be 'SLIM' or 'BH' |
| 1001 | windowSize / minCpGCount < 1, minDifference outside [0,1], maxQValue outside (0,1], site level outside [0,1] or negative coverage |

## Examples

### Example 1: Hypermethylated region

Control unmethylated, treatment fully methylated at positions 10/20/30 (one window):

**Response:**
```json
{ "regions": [ { "start": 10, "end": 30, "meanDifference": 1.0, "pValue": 1.7e-17, "qValue": 0.0, "cpGCount": 3, "annotation": "Hypermethylated" } ] }
```

### Example 2: No difference

Identical samples produce no DMRs:

**Response:**
```json
{ "regions": [] }
```

## Performance

- **Time Complexity:** O(n + w·k) for n sites, w tested windows, k pooled reads per window (O(1) ln k! per table); SLIM adds O(w log w)
- **Space Complexity:** O(n + w·k)

## See Also

- [methylation_profile](methylation_profile.md) — single-sample methylation summary
- [methylation_from_bisulfite](methylation_from_bisulfite.md) — build per-CpG sites from reads
