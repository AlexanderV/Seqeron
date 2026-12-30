# altumage

AltumAge neural-network epigenetic age.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `altumage` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateAltumAge` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

AltumAge epigenetic age in years (de Lima Camillo et al. 2022, npj Aging 8:1): β at 20,318 CpGs standardised with the training centre / scale, then a six-block batch-normalised SELU network (20318 → 32 → 32 → 32 → 32 → 32 → 1) computed in single precision like biolearn's AltumAgeModel. Missing CpGs are imputed by default with the Sesame blood medians as biolearn; 'Skip' sets them to β = 0 (biolearn 'none'); referenceMeans may carry the training centres (biolearn 'altumage_center').

Equals the unmodified biolearn 0.10.1 AltumAgeModel (torch float32) to 2e-3 years (all missing-value modes).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.AltumAgeGpAge.cs#L84](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.AltumAgeGpAge.cs#L84)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `methylationAtClockCpGs` | object | Yes | Methylation values (CpG ID → β 0..1) |
| `missingCpGHandling` | string or null | No | Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' (= β 0, biolearn 'none') |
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
| 1001 | missingCpGHandling must be one of: 'ImputeReferenceMeans', 'Throw', 'Skip' |
| 1001 | N clock CpGs have no methylation value, e.g. cg00000029, ... (Throw; with ImputeReferenceMeans: and no reference mean) |

## Examples

### Example 1: Four CpGs given, the other 20,314 imputed with the Sesame blood medians

**Request:**
```json
{"methylationAtClockCpGs": {"cg00000292": 0.8, "cg00002426": 0.5, "cg00003994": 0.1, "cg00005847": 0.3}}
```

**Response:**
```json
{"clock": "altumage", "value": 37.26992416381836, "clockCpGs": 20318}
```

## Performance

Single call; no external data except the embedded tables.
