# miage

MiAge mitotic age.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `miage` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateMiAge` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MiAge epigenetic mitotic age (Youn & Wang 2018, Oncotarget 9:3) over 268 CpGs: the age n in [10, 10000] minimising Σ (c + bⁿ⁻¹ · d − β)² (bounded scalar minimisation as biolearn). Missing CpGs are imputed with the Sesame blood medians as biolearn; 'Skip' leaves them out of the objective (the authors' meffonym code).

Equals biolearn MiAgeModel and the authors' optimiser (meffonym miage) to 1e-7 relative.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PublishedClocksR6.cs#L302](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PublishedClocksR6.cs#L302)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `methylationAtClockCpGs` | object | Yes | Methylation values (CpG ID → β 0..1) |
| `missingCpGHandling` | string or null | No | Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' |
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

### Example 1: Three of the 268 CpGs given, the rest imputed with the Sesame blood medians

**Request:**
```json
{"methylationAtClockCpGs": {"cg11823511": 0.9, "cg00000029": 0.4, "cg00002719": 0.2}}
```

**Response:**
```json
{"clock": "miage", "value": 873.2035106371156, "clockCpGs": 268}
```

## Performance

Single call; no external data except the embedded tables.
