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

Permutes states by an explicit order or by ChromHMM's greedy emission-correlation / transition ordering. Checked against the jar. With `segments`, their state numbers are relabelled to the new order (`EpigeneticsAnalyzer.ReorderSegments`).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Learn.cs#L918](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Learn.cs#L918)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `model` | string | Yes | ChromHMM model file text |
| `stateOrder` | integer[] | No | Element k is the old 1-based state placed at position k+1 |
| `stateOrdering` | string | No | `emission` (default) or `transition`; used without `stateOrder` |
| `segments` | array or null | No | Segmentation (chromosome, start, end, 1-based state) of the old model to relabel |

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
| `segments` | object[] | Relabelled segments (only when `segments` is given) |

## Errors

- Unparsable model (`FormatException`), or `stateOrder` not a permutation (`ArgumentException`)

## Examples

### Example 1

**Request** (`model` is the text returned by [learn_chromatin_model](learn_chromatin_model.md), abbreviated here):
```json
{"model": "<model text>", "stateOrder": [2, 1], "segments": [{"chromosome": "chr1", "start": 0, "end": 200, "state": 1}]}
```

**Response** (excerpt):
```json
{"segments": [{"chromosome": "chr1", "start": 0, "end": 200, "state": 2}]}
```

## Performance

- **Time Complexity:** O(input size x states)
