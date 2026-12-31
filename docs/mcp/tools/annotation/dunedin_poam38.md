# dunedin_poam38

DunedinPoAm38 pace of aging.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `dunedin_poam38` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateDunedinPoAm38` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

DunedinPoAm38 pace of ageing of a cohort as the authors' PoAmProjector (Belsky 2020, eLife 9:e54870; 46 probes): fewer than the required proportion of probes gives NA for all samples; a sample with too many missing probes gives NA; a probe missing in a few samples takes the cohort mean, in many the Dunedin model mean; −0.0692980470852994 + Σ weight · β. No quantile normalisation. The score depends on the cohort. Null = NA. Research use only (authors' licence).

Equals the authors' PoAmProjector (danbelsky/DunedinPoAm38) on six profiles.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PublishedClocksR6.cs#L401](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PublishedClocksR6.cs#L401)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | array of object | Yes | One probe ID → β map per sample |
| `proportionOfProbesRequired` | number | No | Minimum proportion of probes required (package default 0.8) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `values` | array of number or null |  |

## Errors

| Code | Message |
|------|---------|
| 1001 | samples must hold at least one non-null sample. |
| 1001 | Must be in (0, 1]. (proportionOfProbesRequired) |

## Examples

### Example 1: One sample with the 46 model probes

**Request:**
```json
{"samples": [{"cg02582848": 0.901, "cg03730474": 0.113, "cg03922834": 0.469, "cg04480708": 0.247, "cg05227215": 0.544, "cg05513157": 0.574, "cg05575921": 0.013, "cg06133392": 0.217, "cg07045089": 0.279, "cg07185119": 0.916, "cg07986378": 0.766, "cg08376310": 0.16, "cg09349128": 0.797, "cg09404119": 0.139, "cg10727171": 0.617, "cg10919522": 0.127, "cg11574055": 0.002, "cg11674508": 0.871, "cg11897887": 0.209, "cg13074055": 0.215, "cg13121699": 0.982, "cg14485633": 0.872, "cg14775114": 0.289, "cg15018359": 0.961, "cg19422687": 0.539, "cg19510038": 0.678, "cg19743820": 0.205, "cg20451986": 0.941, "cg21079030": 0.691, "cg21370522": 0.967, "cg21462934": 0.894, "cg21566642": 0.299, "cg21578330": 0.361, "cg21656205": 0.166, "cg21946299": 0.146, "cg22661893": 0.065, "cg23061412": 0.301, "cg24174557": 0.603, "cg25130381": 0.003, "cg25625670": 0.678, "cg25655096": 0.338, "cg25921813": 0.31, "cg26064634": 0.819, "cg26470501": 0.481, "cg26758386": 0.316, "cg27134139": 0.481}]}
```

**Response:**
```json
{"values": [-0.6147823061177419]}
```

### Example 2: One sample with a single probe: below the required proportion, so NA

**Request:**
```json
{"samples": [{"cg02582848": 0.5}]}
```

**Response:**
```json
{"values": [null]}
```

## Performance

Single call; no external data except the embedded tables.
