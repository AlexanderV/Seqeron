# hybrid_impute_clock_matrix

biolearn hybrid_impute for a sample matrix.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `hybrid_impute_clock_matrix` |
| **Method ID** | `EpigeneticsAnalyzer.HybridImputeClockMatrix` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Cohort imputation of clock CpGs as biolearn's hybrid_impute: a CpG measured (present, not NaN) in at least threshold of the samples takes the cohort mean where missing; every other clock CpG takes the reference mean in all samples (default: Sesame 450K medians; referenceSet 'sesame_epic' = Sesame EPIC medians). Returns one complete map per sample over the clock's CpGs; feed it to epigenetic_age.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ClockReferenceMeans.cs#L133](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ClockReferenceMeans.cs#L133)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | object[] | Yes | One CpG ID → β map per sample |
| `model` | string | No | Clock whose CpGs are completed: 'horvath2013', 'skin_blood', 'phenoage' or 'custom' (requiredCpGs) (default "horvath2013") |
| `requiredCpGs` | array or null | No | CpG IDs to complete (model 'custom' only) |
| `referenceMeans` | object or null | No | Reference mean β per CpG (overrides referenceSet) |
| `threshold` | number | No | Minimum observed fraction (0, 1] to use the cohort mean (biolearn default 0.8) |
| `referenceSet` | string | No | Built-in reference when referenceMeans is absent: 'sesame450k' (default, as biolearn) or 'sesame_epic' (Sesame EPIC blood medians) (default "sesame450k") |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `samples` | object[] | One complete CpG -> β map per sample, in input order |

## Errors

| Code | Message |
|------|---------|
| 1001 | At least one sample is required |
| 1001 | threshold must be in (0, 1] |
| 1001 | requiredCpGs is required for model custom and only allowed there |
| 1001 | A CpG needs the reference but has no reference mean |

## Examples

### Example 1: Below-threshold CpG takes the reference

**Request:**
```json
{"samples": [{"A": 0.9}, {}], "model": "custom", "requiredCpGs": ["A"], "referenceMeans": {"A": 0.25}}
```

**Response:**
```json
{"samples": [{"A": 0.25}, {"A": 0.25}]}
```

## Performance

- **Time Complexity:** O(samples * CpGs)

## See Also

- [epigenetic_age](epigenetic_age.md)
