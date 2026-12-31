# zhang_blup_age

Zhang 2019 BLUP epigenetic age.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `zhang_blup_age` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateZhangBlupAges` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

DNAm age of a cohort by the Zhang et al. (2019, Genome Med 11:54) BLUP predictor (319,607 CpGs), exactly the authors' pred.R: a missing β takes the CpG's mean over the samples that have it, every sample is standardised over ALL its CpGs, then 91.15396 + Σ coef · z over the predictor CpGs found in the data. Pass whole arrays of every sample. Null = undefined (zero standard deviation).

Equals the authors' pred.R with blup.coef on a cohort of three (1e-9 relative).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PublishedClocksR6.cs#L380](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PublishedClocksR6.cs#L380)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | array of object | Yes | One CpG ID → β map per sample, each over the whole array |
| `missingCpGHandling` | string | No | Missing predictor CpGs: 'Skip' (default, the authors' script) or 'Throw' |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `values` | array of number |  |

## Errors

| Code | Message |
|------|---------|
| 1001 | samples must hold at least one non-null sample. |

## Examples

### Example 1: Two samples with three CpGs each (the whole array should be passed in practice)

**Request:**
```json
{"samples": [{"cg00000029": 0.4, "cg00000108": 0.9, "cg00000165": 0.1}, {"cg00000029": 0.5, "cg00000108": 0.8, "cg00000165": 0.2}]}
```

**Response:**
```json
{"values": [91.12376076268527, 91.1267763830399]}
```

## Performance

Single call; no external data except the embedded tables.
