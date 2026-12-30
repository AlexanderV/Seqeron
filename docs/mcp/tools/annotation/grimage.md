# grimage

GrimAge / GrimAge2.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `grimage` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateGrimAge` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

DNAmGrimAge (Lu 2019, version 'v1') or GrimAge2 (Lu 2022, 'v2', default) of one sample: DNAm surrogates of plasma proteins and pack-years (+ log CRP and log HbA1c in v2) from the CpG beta-values and the chronological age, then the Cox score COX = sum weight * (surrogates, age, female) calibrated to years, (COX - m_cox) / sd_cox * sd_age + m_age. Missing CpGs are imputed by default with the Sesame blood medians as biolearn. Clock Foundation / UCLA licence terms apply to commercial use.

Equals biolearn's GrimAge1 / GrimAge2 models (DNAmGrimAge and every surrogate, 4e-6 vs pyaging). Feed the DNAmGrimAge of a cohort to grimage_acceleration.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PublishedClocks.cs#L469](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PublishedClocks.cs#L469)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `methylationAtClockCpGs` | object | Yes | Methylation values (CpG ID to beta 0..1) |
| `chronologicalAge` | number | Yes | Chronological age in years |
| `isFemale` | boolean | Yes | True for a female sample |
| `version` | string | No | 'v2' (GrimAge2, default) or 'v1' (GrimAge) |
| `missingCpGHandling` | string | No | Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' (= beta 0, not a published procedure) |
| `referenceMeans` | object or null | No | Reference mean beta per CpG for imputation (overrides referenceSet) |
| `referenceSet` | string | No | Built-in imputation reference: 'sesame450k' (default, as biolearn) or 'sesame_epic' |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `grimAge` | number | DNAmGrimAge, years |
| `coxScore` | number | Cox linear predictor before the calibration to years |
| `surrogates` | object | DNAm surrogate values by name |

## Errors

| Code | Message |
|------|---------|
| 1001 | Methylation map cannot be null or empty |
| 1001 | Unknown version (use 'v1' or 'v2') |
| 1001 | chronologicalAge must be finite |
| 1001 | A clock CpG is missing and missingCpGHandling is 'Throw' |

## Examples

### Example 1: One unrelated CpG with Skip handling (every surrogate reduces to its intercept and age term; illustrates the call, not a recommended use)

**Request:**
```json
{"methylationAtClockCpGs": {"cg00000029": 0.5}, "chronologicalAge": 50, "isFemale": true, "version": "v2", "missingCpGHandling": "Skip"}
```

**Response:**
```json
{"grimAge": 61.21899816362077, "coxScore": 14.78138191216666, "surrogates": {"DNAmGDF15": 2443.366237895073, "DNAmB2M": 1937299.16609172, "DNAmCystatinC": 1221011.8647043286, "DNAmTIMP1": 22206.49481496315, "DNAmADM": 337.3540535947012, "DNAmPAI1": -1129.60174404828, "DNAmLeptin": 7210.06255474872, "DNAmPACKYRS": -24.88982770852805, "DNAmlogCRP": -0.231448447404901, "DNAmlogA1C": 1.615775902778864}}
```

## Performance

- **Time Complexity:** O(CpGs)

## See Also

- [epigenetic_age](epigenetic_age.md)
- [epigenetic_age_cohort](epigenetic_age_cohort.md)
