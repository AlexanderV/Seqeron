# phenotypic_age

Clinical Phenotypic Age (Levine 2018).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `phenotypic_age` |
| **Method ID** | `EpigeneticsAnalyzer.CalculatePhenotypicAge` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Clinical (blood-chemistry) Phenotypic Age of Levine et al. 2018 and its 10-year all-cause mortality score (Gompertz model) from nine biomarkers and chronological age. This is the target of the DNAm PhenoAge methylation clock, not the clock itself.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PhenoAgeClock.cs#L634](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PhenoAgeClock.cs#L634)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `ageYears` | number | Yes | Chronological age, years |
| `albuminGPerL` | number | Yes | Serum albumin, g/L |
| `creatinineUmolPerL` | number | Yes | Serum creatinine, umol/L |
| `glucoseMmolPerL` | number | Yes | Serum glucose, mmol/L |
| `cReactiveProteinMgPerDl` | number | Yes | C-reactive protein, mg/dL (> 0) |
| `lymphocytePercent` | number | Yes | Lymphocyte percentage, % |
| `meanCellVolumeFl` | number | Yes | Mean cell volume, fL |
| `redCellDistributionWidthPercent` | number | Yes | Red cell distribution width, % |
| `alkalinePhosphataseUPerL` | number | Yes | Alkaline phosphatase, U/L |
| `whiteBloodCellCount1000PerUl` | number | Yes | White blood cell count, 1000 cells/uL |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `phenotypicAge` | number | Years |
| `mortalityScore` | number | 10-year mortality score in [0,1] |

## Errors

| Code | Message |
|------|---------|
| 1001 | A value is not finite, or C-reactive protein is not positive |

## Examples

### Example 1: 45-year-old

**Request:**
```json
{"ageYears": 45, "albuminGPerL": 42, "creatinineUmolPerL": 80, "glucoseMmolPerL": 5, "cReactiveProteinMgPerDl": 0.3, "lymphocytePercent": 30, "meanCellVolumeFl": 90, "redCellDistributionWidthPercent": 13, "alkalinePhosphataseUPerL": 70, "whiteBloodCellCount1000PerUl": 6.5}
```

**Response:**
```json
{"phenotypicAge": 39.96928174607777, "mortalityScore": 0.018934196045738205}
```

## Performance

- **Time Complexity:** O(1)

## See Also

- [epigenetic_age](epigenetic_age.md)
