# published_clock

Further published linear clocks.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `published_clock` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateFurtherClock` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Value of one published DNA-methylation clock: bohlin (cord-blood gestational age, days), knight (weeks), lee_control / lee_robust / lee_refined_robust and mayne (placental gestational age, weeks), zhang_mortality (Zhang 2017 10-CpG mortality score), dunedinpoam38 (pace of ageing), hrsinch_phenoage, ying_adaptage / ying_causage / ying_damage, epitoc1 (mean β of 385 CpGs), stoch / stocp / stocz (stochastic clocks), dnamclockcortical (Shireby 2020, brain). Σ coef · β + intercept with the clock's transform. Missing (absent or NaN) CpGs are imputed by default with the Sesame blood medians as biolearn (DunedinPoAm38 and the cortical clock default to the authors' reference means); referenceSet 'sesame_epic' for EPIC data, or referenceMeans.

Equals the unmodified biolearn 0.10.1 ModelGallery (1e-9 relative) on three complete and two incomplete profiles per clock; EpiTOC1 equals the authors' epiTOC1; Knight and DunedinPoAm38 use the primary-source intercepts (biolearn rounds them).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PublishedClocksR6.cs#L174](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PublishedClocksR6.cs#L174)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `clock` | string | Yes | Clock name: bohlin, knight, lee_control, lee_robust, lee_refined_robust, mayne, zhang_mortality, dunedinpoam38, hrsinch_phenoage, ying_adaptage, ying_causage, ying_damage, epitoc1, stoch, stocp, stocz, dnamclockcortical |
| `methylationAtClockCpGs` | object | Yes | Methylation values at the clock CpGs (CpG ID → β 0..1) |
| `missingCpGHandling` | string or null | No | Missing CpGs: 'ImputeReferenceMeans' (default), 'Throw' or 'Skip' (EpiTOC1: mean of the present CpGs; others: β 0, not a published procedure) |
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
| 1001 | clock must be one of: 'bohlin', 'knight', 'lee_control', ... |
| 1001 | missingCpGHandling must be one of: 'ImputeReferenceMeans', 'Throw', 'Skip' |
| 1001 | N clock CpGs have no methylation value, e.g. cg00000029, ... (Throw; with ImputeReferenceMeans: and no reference mean) |

## Examples

### Example 1: Zhang 2017 mortality score of the ten CpGs, none missing

**Request:**
```json
{"clock": "zhang_mortality", "methylationAtClockCpGs": {"cg01612140": 0.623, "cg05575921": 0.742, "cg06126421": 0.795, "cg08362785": 0.942, "cg10321156": 0.74, "cg14975410": 0.922, "cg19572487": 0.029, "cg23665802": 0.466, "cg24704287": 0.943, "cg25983901": 0.649}, "missingCpGHandling": "Throw"}
```

**Response:**
```json
{"clock": "zhang_mortality", "value": -4.18031333, "clockCpGs": 10}
```

## Performance

Single call; no external data except the embedded tables.
