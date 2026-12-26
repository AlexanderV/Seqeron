# eval_chromatin_subset

ChromHMM EvalSubset (v1.28).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `eval_chromatin_subset` |
| **Method ID** | `EpigeneticsAnalyzer.EvalSubset` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ChromHMM EvalSubset (v1.28): applies the model with the excluded marks treated as missing and cross-tabulates each bin's state against its all-marks state (hard: states or segments; soft: posterior). Returns the confusion counts, the row-normalized matrix and ChromHMM's confusion file text. `many`, `scaleBeta`, `lowMemory` are the jar's `-many`, `-scalebeta`, `-lowmem` switches.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Selection.cs#L367](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Selection.cs#L341)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md) (section 5.3)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `model` | string | Yes | ChromHMM model file text |
| `sequences` | array | Yes | {bins[bin][mark], and one of states (1-based), segments, posterior} |
| `includeMarks` | string | Yes | 0/1 per model mark |
| `binSize` | integer | No | -b, default 200 (segments) |
| `stateLabel` | string | No | State label letter, default E |
| `many` | boolean | No | `-many`: emission products rescaled mark by mark (several hundred marks); default false (the jar's default path) |
| `scaleBeta` | boolean | No | `-scalebeta`: backward variables normalised by their sum, alpha/beta floored at 1e-300; default false |
| `lowMemory` | boolean | No | `-lowmem`: one sequence's emission table at a time; the numbers are unchanged; default false |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `includeMarks` | string | Mask |
| `marks` | array | Included marks |
| `confusion` | array | [full state][subset state] |
| `normalized` | array | Row-normalized; `null` for a state with no bin (0/0, printed as U+FFFD in `text`, as ChromHMM does) |
| `text` | string | ChromHMM confusion file text |

## Errors

- Mask length/characters, sequence without or with both assignments (ArgumentException); unparsable model (FormatException)

## Examples

### Example 1

**Request**:
```json
{"model": "3\t2\tE\t-1.0\t1\nprobinit\t1\t0.5\nprobinit\t2\t0.3\nprobinit\t3\t0.2\ntransitionprobs\t1\t1\t0.8\ntransitionprobs\t1\t2\t0.1\ntransitionprobs\t1\t3\t0.1\ntransitionprobs\t2\t1\t0.1\ntransitionprobs\t2\t2\t0.8\ntransitionprobs\t2\t3\t0.1\ntransitionprobs\t3\t1\t0.1\ntransitionprobs\t3\t2\t0.1\ntransitionprobs\t3\t3\t0.8\nemissionprobs\t1\t0\tm1\t0\t0.1\nemissionprobs\t1\t0\tm1\t1\t0.9\nemissionprobs\t1\t1\tm2\t0\t0.1\nemissionprobs\t1\t1\tm2\t1\t0.9\nemissionprobs\t2\t0\tm1\t0\t0.1\nemissionprobs\t2\t0\tm1\t1\t0.9\nemissionprobs\t2\t1\tm2\t0\t0.2\nemissionprobs\t2\t1\tm2\t1\t0.8\nemissionprobs\t3\t0\tm1\t0\t0.9\nemissionprobs\t3\t0\tm1\t1\t0.1\nemissionprobs\t3\t1\tm2\t0\t0.9\nemissionprobs\t3\t1\tm2\t1\t0.1\n", "sequences": [{"bins": [[1, 1], [1, 0], [0, 1], [0, 0]], "states": [1, 1, 3, 3]}], "includeMarks": "10"}
```

**Response**: `confusion` sums to 4 bins

## Performance

- **Time Complexity:** O(input size)
