# dunedin_pace

DunedinPACE.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `dunedin_pace` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateDunedinPace` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

DunedinPACE pace of aging (Belsky et al. 2022) of a cohort as the official PACEProjector: requires the proportion of the 173 model and 20,000 gold-standard probes, adds absent gold-standard probes with their gold mean, removes samples with too many missing probes, imputes probes missing in a few samples with the cohort mean and in many with the Dunedin model mean, quantile-normalises every sample to the gold-standard means and returns -1.9498585554021499 + sum weight * beta. EPICv2 replicate suffixes (TC / BC) are averaged and the proportion lowered to 0.7. The score depends on the cohort: pass whole cohorts. Null = NA.

Equals the unmodified DunedinPACE R package (danbelsky/DunedinPACE, GPL-3; preprocessCore 1.68.0) to 1e-10 on 12 cases (complete, missing-probe and EPICv2 cohorts); pyaging agrees to 7e-8.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PublishedClocks.cs#L642](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PublishedClocks.cs#L642)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | array of object | Yes | One probe ID to beta map per sample (whole array; NaN or absent = missing) |
| `proportionOfProbesRequired` | number | No | Minimum proportion of probes required (package default 0.8) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `pace` | array of number or null | Pace of aging per sample, years of biological aging per chronological year; null = NA |

## Errors

| Code | Message |
|------|---------|
| 1001 | samples must hold at least one non-null sample |
| 1001 | proportionOfProbesRequired must lie in (0, 1] |

## Examples

### Example 1: One sample with a single probe: far below the required proportion, so NA

**Request:**
```json
{"samples": [{"cg1": 0.1}]}
```

**Response:**
```json
{"pace": [null]}
```

## Performance

- **Time Complexity:** O(probes x samples)

## See Also

- [epigenetic_age](epigenetic_age.md)
- [epigenetic_age_cohort](epigenetic_age_cohort.md)
