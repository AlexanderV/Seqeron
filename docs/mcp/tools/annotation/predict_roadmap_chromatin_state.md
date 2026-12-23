# predict_roadmap_chromatin_state

Single-locus ChromHMM decoding.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `predict_roadmap_chromatin_state` |
| **Method ID** | `EpigeneticsAnalyzer.ChromHmmModel.DecodeLocus` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Decode one locus without genomic context with a ChromHMM model: P(state | marks) ∝ prior · Π P(mark | state). Models: the embedded Roadmap 'Roadmap18' (default; mark order H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3) or 'Roadmap15' (H3K27me3, H3K36me3, H3K4me1, H3K4me3, H3K9me3), or any ChromHMM model file text. Returns the maximum-posterior state (1-based), its Roadmap mnemonic, posterior, the nine-class summary (Roadmap models only) and all posteriors.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.cs#L272](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.cs#L272)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `observation` | integer[] | Yes | One value per mark in the model's mark order (see marks in the result): 0 = absent, 1 = present, 2 = missing |
| `model` | string | No | 'Roadmap18' (default) or 'Roadmap15'; ignored with modelText |
| `modelText` | string or null | No | ChromHMM model file text to use instead of the embedded models |
| `prior` | string | No | State prior: 'Stationary' (default), 'Initial' or 'Uniform' |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `state` | integer | 1-based state number |
| `mnemonic` | string | State name |
| `posterior` | number | Its posterior |
| `collapsedState` | string or null | Nine-class summary; null for a supplied model |
| `marks` | string[] | Mark order of the model |
| `posteriors` | number[] | Posterior of every state |

## Errors

| Code | Message |
|------|---------|
| 1001 | Exactly one observation per mark is required |
| 1001 | An observation must be 0, 1 or 2 |
| 1001 | Unknown model or prior |
| 1001 | Not a ChromHMM model file |

## Examples

### Example 1: H3K27me3 only

**Request:**
```json
{"observation": [0, 1, 0, 0, 0, 0]}
```

**Response:**
```json
{"state": 16, "mnemonic": "ReprPC", "posterior": 0.5556787790142724, "collapsedState": "Repressed", "marks": ["H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K9me3"], "posteriors": [4.3911465806955455e-06, 0.00023321214719142084, 8.61645952823122e-09, 1.1154774782225873e-05, 0.0007880276886571257, 0.0025905732938526238, 0.00011141004521687741, 4.516368352160233e-07, 1.0515372331509308e-05, 0.0004969901530675192, 0.0017069693055743412, 0.002159986330178851, 0.004409115270798411, 0.0008400776033299119, 0.020311396243088586, 0.5556787790142724, 0.35571386192466553, 0.05493307943311721 ...
```

## Performance

- **Time Complexity:** O(states * marks)

## See Also

- [segment_chromatin_states](segment_chromatin_states.md)
- [predict_chromatin_state](predict_chromatin_state.md)
