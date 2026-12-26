# find_dmrs

Identify differentially methylated regions (DMRs) between two methylation samples.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_dmrs` |
| **Method ID** | `EpigeneticsAnalyzer.FindDMRsWithReplicates` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Implements the methylKit DMR pipeline (Akalin et al. 2012). CpG positions are assigned to
fixed windows of `windowSize` bp (window `k` covers `[k·stepSize, k·stepSize + windowSize)`; `stepSize` defaults to
`windowSize`, i.e. non-overlapping, default 1000). Per sample
the methylated/unmethylated read counts of each window are pooled; a window needs at least `minCpGCount` covered
cytosines in a sample to count for it and is tested only if every sample (or `minSamplesPerGroup` of each group)
covers it. With one sample per group each window gets a two-sided Fisher's-exact p-value (or mid-p) on the pooled 2×2
table. With replicates (`additionalControlSamples` / `additionalTreatmentSamples`) each window is tested by logistic
regression of the per-sample counts on the group (plus `covariates`), optionally corrected for overdispersion (`MN`,
`shrinkMN`), F or χ² likelihood-ratio test. The q-value is computed over all tested windows (`qValueMethod`: `SLIM`, the
methylKit default, `BH`/`fdr`, `holm`, `hochberg`, `hommel`, `bonferroni`, `BY`, `none`, `qvalue`). A window is reported when `q < maxQValue` (default 0.01) and its pooled methylation difference
(`C₂/(C₂+T₂) − C₁/(C₁+T₁)`, treatment − control, fraction) exceeds `minDifference` in absolute value (strict `>`,
default 0.25; `direction` restricts to hyper or hypo). It is labelled **Hypermethylated** when the treatment is higher than the control (positive
difference) or **Hypomethylated** when lower. SLIM q-values are meaningful for many windows only (with a handful of
windows every q is ≈ 0); use `BH` for small inputs.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.Dmr.cs#L307](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.Dmr.cs#L307)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sample1` | array | Yes | Control sample methylation sites |
| `sample2` | array | Yes | Treatment sample methylation sites |
| `windowSize` | integer | No | Tiling window width in bp (default 1000) |
| `minDifference` | number | No | Minimum absolute pooled methylation difference (0..1), strict (default 0.25) |
| `minCpGCount` | integer | No | Minimum covered cytosines per sample and window = methylKit `tileMethylCounts` `cov.bases` (default 0; was 3 before audit R3-A7.4) |
| `maxQValue` | number | No | q-value cutoff in (0,1], strict (default 0.01) |
| `qValueMethod` | string | No | `SLIM` (default), `BH`, `fdr`, `holm`, `hochberg`, `hommel`, `bonferroni`, `BY`, `none`, `qvalue` |
| `stepSize` | integer | No | Distance between window starts (default `windowSize`) |
| `destrand` | boolean | No | Pool both strands of each CpG (default false) |
| `direction` | string | No | `all` (default), `hyper`, `hypo` |
| `additionalControlSamples` | array of arrays | No | Further control replicates |
| `additionalTreatmentSamples` | array of arrays | No | Further treatment replicates |
| `pairTest` | string | No | One sample per group: `fisher` (default), `midp` |
| `overdispersion` | string | No | Replicates: `none` (default), `MN`, `shrinkMN` |
| `test` | string | No | Replicates: `F` (default), `Chisq` |
| `effect` | string | No | Replicates: `wmean` (default), `mean`, `predicted` |
| `minSamplesPerGroup` | integer | No | Replicates: `min.per.group` (default all samples) |
| `covariates` | array of arrays | No | Replicates: numeric covariates, one row per sample, controls first |
| `context` | string | No | `none` (default, all sites), `CpG`, `CHG` or `CHH`: keep only sites of that type (methylKit `methRead(context=)`) before de-duplication, strand pooling and tiling |
| `minCoverage` | number | No | methylKit `filterByCoverage` `lo.count`, per sample before tiling: drop sites with coverage below this (default off) |
| `lowCoveragePercentile` | number | No | `lo.perc` in [0,100] (overrides `minCoverage`; R `quantile` type 7) |
| `maxCoverage` | number | No | `hi.count`: drop sites with coverage at or above this (exclusive) |
| `highCoveragePercentile` | number | No | `hi.perc` in [0,100], e.g. 99.9 (overrides `maxCoverage`) |
| `normalizeCoverage` | string | No | methylKit `normalizeCoverage` across samples after the filter: `none` (default), `median`, `mean` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `regions[].start` | integer | First covered CpG of the window |
| `regions[].end` | integer | Last covered CpG of the window |
| `regions[].meanDifference` | number | Pooled methylation difference C₂/(C₂+T₂) − C₁/(C₁+T₁) (coverage-weighted) |
| `regions[].pValue` | number | Fisher exact / mid-p (one sample per group) or logistic-regression test (replicates) |
| `regions[].qValue` | number | Adjusted p-value over all tested windows |
| `regions[].cpGCount` | integer | Number of distinct covered CpG sites in the window |
| `regions[].annotation` | string | `Hypermethylated` or `Hypomethylated` |

## Errors

| Code | Message |
|------|---------|
| 1001 | sample1 cannot be null |
| 1001 | sample2 cannot be null |
| 1001 | Both samples cannot be empty |
| 1001 | `<parameter>` must be one of … (unknown choice) |
| 1001 | Too many covariates/too few replicates; malformed covariate table |
| 1001 | windowSize < 1 or minCpGCount < 0, minDifference outside [0,1], maxQValue outside (0,1], site level outside [0,1] or negative coverage |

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

- **Time Complexity:** O(n + w·k) for n sites, w tested windows, k pooled reads per window (O(1) ln k! per table); SLIM adds O(w log w); replicates add O(w·s·c²·i) for s samples, c columns, i ≤ 25 IRLS iterations
- **Space Complexity:** O(n + w·k)

## See Also

- [methylation_profile](methylation_profile.md) — single-sample methylation summary
- [methylation_from_bisulfite](methylation_from_bisulfite.md) — build per-CpG sites from reads
