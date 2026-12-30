# zhang_epigenetic_age

Zhang 2019 Elastic-Net Age.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `zhang_epigenetic_age` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateZhangElasticNetAges` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

DNAm age of a cohort by the Zhang et al. (2019, Genome Med 11:54) elastic-net predictor, exactly the authors' pred.R: a missing beta takes the mean of that CpG over the samples that have it (a CpG missing everywhere is dropped), every sample is standardised over ALL its CpGs (z-score), then 65.79295 + sum coef * z over the 514 clock CpGs found in the data (a missing clock CpG is skipped, as the script, unless missingCpGHandling is 'Throw'). Pass the whole array of every sample, not only the clock CpGs. Null = undefined (zero standard deviation).

Equals the unmodified pred.R of the authors (CC BY 4.0 repository) to 1e-9. pyaging standardises over the 514 clock CpGs only and therefore differs from the reference.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PublishedClocks.cs#L277](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PublishedClocks.cs#L277)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | array of object | Yes | One CpG ID to beta map per sample, each over the whole array |
| `missingCpGHandling` | string | No | Missing clock CpGs: 'Skip' (default, the authors' script) or 'Throw' |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ages` | array of number or null | DNAm age per sample, years |

## Errors

| Code | Message |
|------|---------|
| 1001 | samples must hold at least one non-null sample |
| 1001 | Unknown missingCpGHandling (use 'Skip' or 'Throw') |
| 1001 | At least two CpGs with a value are required |
| 1001 | A clock CpG is missing and missingCpGHandling is 'Throw' |

## Examples

### Example 1: Two samples with no clock CpG: the partial sum is the intercept

**Request:**
```json
{"samples": [{"cg1": 0.1, "cg2": 0.9}, {"cg1": 0.2, "cg2": 0.7}]}
```

**Response:**
```json
{"ages": [65.79295, 65.79295]}
```

## Performance

- **Time Complexity:** O(probes x samples)

## See Also

- [epigenetic_age](epigenetic_age.md)
- [epigenetic_age_cohort](epigenetic_age_cohort.md)
