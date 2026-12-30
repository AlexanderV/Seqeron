# dnam_telomere_length

DNAm Telomere Length (DNAmTL).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `dnam_telomere_length` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateDnamTelomereLength` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

DNA-methylation estimator of leukocyte telomere length, DNAmTL (Lu et al. 2019, Aging 11:5895): 7.924780053 + sum coef * beta over 140 CpGs, in kilobases (no transform). Missing (absent or NaN) CpGs are imputed by default with the Sesame blood medians as biolearn (referenceSet 'sesame_epic' for EPIC-array data, or referenceMeans).

Equals biolearn's DNAmTL model (full precision) and pyaging's (float32) to 1.5e-6; the journal supplement was not machine-reachable. Clock Foundation / UCLA licence terms apply to commercial use.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PublishedClocks.cs#L234](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PublishedClocks.cs#L234)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `methylationAtClockCpGs` | object | Yes | Methylation values at the clock CpGs (CpG ID to beta 0..1) |
| `missingCpGHandling` | string | No | Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' (= beta 0, not a published procedure) |
| `referenceMeans` | object or null | No | Reference mean beta per CpG for imputation (overrides referenceSet) |
| `referenceSet` | string | No | Built-in imputation reference: 'sesame450k' (default, as biolearn) or 'sesame_epic' |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `telomereLengthKb` | number | DNAmTL, kilobases |

## Errors

| Code | Message |
|------|---------|
| 1001 | Methylation map cannot be null or empty |
| 1001 | Unknown missingCpGHandling / referenceSet value |
| 1001 | A clock CpG is missing and missingCpGHandling is 'Throw' |

## Examples

### Example 1: One CpG with Skip handling (beta 0.5 at cg05528516, coefficient -0.034901855)

**Request:**
```json
{"methylationAtClockCpGs": {"cg05528516": 0.5}, "missingCpGHandling": "Skip"}
```

**Response:**
```json
{"telomereLengthKb": 7.9073291255}
```

## Performance

- **Time Complexity:** O(CpGs)

## See Also

- [epigenetic_age](epigenetic_age.md)
- [epigenetic_age_cohort](epigenetic_age_cohort.md)
