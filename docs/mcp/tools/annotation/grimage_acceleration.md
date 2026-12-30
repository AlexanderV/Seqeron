# grimage_acceleration

GrimAge Age Acceleration.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `grimage_acceleration` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateGrimAgeAcceleration` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

AgeAccelGrim of a cohort: the residuals of DNAmGrimAge regressed on chronological age (ordinary least squares with intercept, as biolearn's GrimageModel).

Needs at least two samples with different ages.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PublishedClocks.cs#L526](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PublishedClocks.cs#L526)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chronologicalAges` | array of number | Yes | Chronological ages of the samples |
| `grimAges` | array of number | Yes | DNAmGrimAge of the samples, same order (from grimage) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ageAcceleration` | array of number | AgeAccelGrim of every sample |

## Errors

| Code | Message |
|------|---------|
| 1001 | Arrays must have the same length of at least 2 |
| 1001 | The ages have no variance |

## Examples

### Example 1: Three samples

**Request:**
```json
{"chronologicalAges": [40, 50, 60], "grimAges": [43, 52, 66]}
```

**Response:**
```json
{"ageAcceleration": [0.8333333333333286, -1.6666666666666643, 0.8333333333333286]}
```

## Performance

- **Time Complexity:** O(CpGs)

## See Also

- [epigenetic_age](epigenetic_age.md)
- [epigenetic_age_cohort](epigenetic_age_cohort.md)
