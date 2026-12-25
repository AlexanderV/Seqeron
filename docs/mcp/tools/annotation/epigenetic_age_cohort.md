# epigenetic_age_cohort

Horvath DNAm age of a cohort (StepwiseAnalysis.R).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `epigenetic_age_cohort` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Horvath (2013) DNAm age of several samples as the multi-sample path of StepwiseAnalysis.R: missing β are imputed by cohort impute.knn (CpGs × samples, k = 10) when there is more than one sample and fewer than 3000 missing per sample, otherwise by the gold standard (single sample) or left missing (3000 or more; then no BMIQ); optional BMIQ calibration of every sample to the 21,368-probe gold standard; 353-CpG clock + anti.trafo. Probes of the gold standard that no row supplies take their gold-standard value. Missing = null; an age is null when a clock CpG stays missing.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ImputeKnn.cs#L421](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ImputeKnn.cs#L421)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `probes` | string[] | Yes | Illumina CpG identifier of every row (the row order matters for ties and for the clustering branch of impute.knn) |
| `beta` | number?[][] | Yes | β-values, one row per probe, one column per sample; null = missing |
| `normalizeBmiq` | boolean | No | BMIQ-calibrate every sample to the gold standard (script default TRUE) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ages` | number?[] | DNAm age per sample (years); null when a clock CpG stays missing |
| `missingPerSample` | integer[] | Missing β per sample in the supplied matrix (noMissingPerSample) |
| `knnImputed` | boolean | The cohort impute.knn step ran |
| `normalized` | boolean | The BMIQ calibration was applied |

## Errors

| Code | Message |
|------|---------|
| 1001 | beta must be a rectangular array with one row per probe |
| 1001 | Duplicate probe |
| 1001 | A β-value is infinite |

## Examples

### Example 1: One sample, two clock CpGs, gold standard for the rest

**Request:**
```json
{"probes": ["cg00075967", "cg00374717"], "beta": [[0.5], [0.9]], "normalizeBmiq": false}
```

**Response:**
```json
{"ages": [36.4190889408851], "missingPerSample": [0], "knnImputed": false, "normalized": false}
```

## Performance

- **Complexity:** BMIQ calibration dominates (about 1 s per sample); impute.knn is O(p² · n) per block of at most 1500 CpGs.

## See Also

- [epigenetic_age](epigenetic_age.md)
- [impute_knn](impute_knn.md)
- [bmiq_calibrate](bmiq_calibrate.md)
