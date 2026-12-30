# gp_age

GP-age Gaussian-process epigenetic age.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `gp_age` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateGpAge` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

GP-age blood epigenetic age in years (Varshavsky et al. 2023, Cell Rep Methods 3:100638): the posterior mean of the published Gaussian-process regression (RBF kernel over 8,085-8,337 training profiles) of 10, 30, 71 CpGs or the variants a, b, c (18, 32, 21 CpGs). Missing CpGs are imputed by default with the Sesame blood medians as biolearn; 'Skip' uses the training mean of the CpG.

Equals the GPy posterior mean of the published models (numpy reproduction of GPy's prediction) to 1e-8 for all six models.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.AltumAgeGpAge.cs#L221](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.AltumAgeGpAge.cs#L221)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `model` | string | Yes | Model: '10', '30', '71', 'a', 'b' or 'c' |
| `methylationAtClockCpGs` | object | Yes | Methylation values (CpG ID → β 0..1) |
| `missingCpGHandling` | string or null | No | Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' (= training mean) |
| `referenceMeans` | object or null | No | Reference mean β per CpG for imputation (overrides referenceSet) |
| `referenceSet` | string | No | Built-in imputation reference: 'sesame450k' (default) or 'sesame_epic' |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `clock` | string |  |
| `value` | number |  |
| `clockCpGs` | integer |  |

## Errors

| Code | Message |
|------|---------|
| 1001 | Methylation map cannot be null or empty |
| 1001 | model must be one of: '10', '30', '71', 'a', 'b', 'c' |
| 1001 | N clock CpGs have no methylation value, e.g. cg00000029, ... (Throw; with ImputeReferenceMeans: and no reference mean) |

## Examples

### Example 1: Model 10 with its ten CpGs, none missing

**Request:**
```json
{"model": "10", "methylationAtClockCpGs": {"cg16867657": 0.705, "cg06639320": 0.057, "cg04875128": 0.975, "cg19283806": 0.023, "cg07553761": 0.75, "cg08128734": 0.845, "cg12934382": 0.018, "cg00573770": 0.788, "cg23479922": 0.366, "cg10501210": 0.579}, "missingCpGHandling": "Throw"}
```

**Response:**
```json
{"clock": "gpage_10", "value": 17.6789534770183, "clockCpGs": 10}
```

## Performance

Single call; no external data except the embedded tables.
