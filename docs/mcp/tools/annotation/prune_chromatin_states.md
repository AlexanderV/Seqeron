# prune_chromatin_states

ChromHMM StatePruning (v1.28).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `prune_chromatin_states` |
| **Method ID** | `EpigeneticsAnalyzer.StatePruning` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ChromHMM StatePruning (v1.28): greedily prunes states of the highest-likelihood model, removing at each step the state that keeps the largest total agreement (minus Euclidean distance, or correlation) of all other models' states with their closest remaining state. Returns the nested initialization models elim_N_<model>. Model names must start with model_; list order decides ties.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Selection.cs#L42](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Selection.cs#L42)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md) (section 5.3)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `models` | array | Yes | Model files {name, text} |
| `euclidean` | boolean | No | true (default) Euclidean distance; false = -correlation |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `steps` | array | stateCount, eliminatedState (1-based), totalAgreement, retainedStates, fileName, model |

## Errors

- No model_ file, unparsable model, marks differ between models (FormatException / ArgumentException)

## Examples

### Example 1

**Request**:
```json
{"models": [{"name": "model_3.txt", "text": "<model text>"}]}
```

**Response**: steps[0].eliminatedState = 1, fileName = `elim_2_model_3.txt`

## Performance

- **Time Complexity:** O(input size)
