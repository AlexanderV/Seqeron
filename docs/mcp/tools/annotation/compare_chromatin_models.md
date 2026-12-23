# compare_chromatin_models

Best emission correlation between the states of models (ChromHMM `CompareModels`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `compare_chromatin_models` |
| **Method ID** | `EpigeneticsAnalyzer.CompareModels` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

For every state of the reference model, the largest Pearson correlation of its emission vector with any state of each other model; marks are matched by name. Checked against the jar.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Analysis.cs#L341](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Analysis.cs#L341)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `referenceModel` | string | Yes | ChromHMM model file text |
| `models` | string[] | Yes | Model file texts |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `bestCorrelation` | number[][] | [referenceState][model] |

## Errors

- A model lacks the reference marks (`ArgumentException`)

## Examples

### Example 1

**Request:**
```json
{"referenceModel": "<model text>", "models": ["<model text>"]}
```

**Response** (the model compared with itself):
```json
{"bestCorrelation": [[1], [1]]}
```

## Performance

- **Time Complexity:** O(input size x states)
