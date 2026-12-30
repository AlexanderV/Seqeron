# epitoc2

EpiTOC2 total number of stem-cell divisions.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `epitoc2` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateEpiToc2` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EpiTOC2 total number of stem-cell divisions per stem cell (Teschendorff 2020, Genome Med 12:56) over 163 CpGs: 2 · mean((β − β0) / (δ · (1 − β0))). Missing CpGs are imputed with the Sesame blood medians as biolearn; 'Skip' averages the present CpGs (na.rm).

Equals the authors' epiTOC2 (aet21/EpiMitClocks) and biolearn EpiTOC2Model.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PublishedClocksR6.cs#L274](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PublishedClocksR6.cs#L274)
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

### Example 1: Three of the 163 CpGs given, the rest imputed with the Sesame blood medians

**Request:**
```json
{"methylationAtClockCpGs": {"cg00001209": 0.1, "cg00002719": 0.2, "cg00003914": 0.3}}
```

**Response:**
```json
{"clock": "epitoc2", "value": 1703.506267418451, "clockCpGs": 163}
```

## Performance

Single call; no external data except the embedded tables.
