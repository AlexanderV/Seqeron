# reorder_chromatin_model

Reorder the states of a ChromHMM model (ChromHMM `Reorder`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `reorder_chromatin_model` |
| **Method ID** | `EpigeneticsAnalyzer.ChromHmmModel.ReorderStates` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Permutes states by an explicit order or by ChromHMM's greedy emission-correlation / transition ordering. Checked against the jar.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Learn.cs#L918](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Learn.cs#L918)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `model` | string | Yes | ChromHMM model file text |
| `stateOrder` | integer[] | No | Element k is the old 1-based state placed at position k+1 |
| `stateOrdering` | string | No | `emission` (default) or `transition`; used without `stateOrder` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `model` | string | Reordered model file text (header log-likelihood and iterations are 0) |
| `marks` | string[] | Mark names |
| `emissions` | number[][] | [state][mark] |
| `transitions` | number[][] | [from][to] |
| `logLikelihood` | null |  |
| `iterations` | null |  |
| `markDisplayOrder` | string[] | Correlation ordering of the marks |

## Errors

- Unparsable model (`FormatException`), or `stateOrder` not a permutation (`ArgumentException`)

## Examples

### Example 1

**Request:**
```json
{"model": "<ChromHMM model file text>", "stateOrder": [2, 1]}
```

## Performance

- **Time Complexity:** O(input size x states)
