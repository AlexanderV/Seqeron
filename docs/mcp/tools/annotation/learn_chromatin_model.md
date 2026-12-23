# learn_chromatin_model

Learn a ChromHMM chromatin-state model from binarized marks (ChromHMM v1.28 `LearnModel`, Ernst & Kellis 2012).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `learn_chromatin_model` |
| **Method ID** | `EpigeneticsAnalyzer.LearnChromHmmModel` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Baum-Welch training of the multivariate-Bernoulli HMM with ChromHMM's defaults: information-gain initialisation, seed 999 visiting order, incremental EM, 200 iterations, convergence 0.001, emission state ordering, transition elimination below 1e-8. `random` replicates `java.util.Random`; `load` smooths a supplied model. Parameters agree with ChromHMM.jar v1.28 to 1e-9 on ten option sets. One matrix corresponds to one ChromHMM binary file; pass them in ordinal file-name order to reproduce the jar. The C# API additionally exposes `-e`, `-t`, `-n`, `-many`, `-scalebeta`, `-nopseudolast`.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Learn.cs#L128](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Learn.cs#L128)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | array | Yes | sequences x bins x marks, 0/1/2 (2 = missing) |
| `markNames` | string[] | Yes | Mark names in column order |
| `numStates` | integer | Yes | Number of states |
| `initialization` | string | No | `information` (default), `random`, `load` |
| `initialModel` | string | No | Model file text for `load` |
| `seed` | integer | No | `-s` (999) |
| `maxIterations` | integer | No | `-r` (200) |
| `convergenceDifference` | number | No | `-d` (0.001; negative disables) |
| `standardEm` | boolean | No | `-p`: one M-step per pass |
| `pseudocounts` | boolean | No | `-pseudo` |
| `stateOrdering` | string | No | `emission` (default), `transition`, `fixed` |
| `informationSmoothing` | number | No | `-h` (0.02) |
| `zeroTransitionPower` | integer | No | `-z` (8) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `model` | string | ChromHMM model file text |
| `marks` | string[] | Mark names |
| `emissions` | number[][] | [state][mark] P(present) |
| `transitions` | number[][] | [from][to] |
| `logLikelihood` | number | Estimated log-likelihood |
| `iterations` | integer | Passes |
| `markDisplayOrder` | string[] | ChromHMM's correlation ordering of the marks |

## Errors

- Empty input, ragged bins, mark count mismatch, unknown option value or missing initial model (`ArgumentException`)
- The information initialisation cannot support `numStates` states, or training degenerated (`InvalidOperationException`)

## Examples

### Example 1

**Request:**
```json
{"sequences": [[[1, 0], [1, 0], [0, 1], [0, 1]]], "markNames": ["H3K4me3", "H3K36me3"], "numStates": 2}
```

## Performance

- **Time Complexity:** O(iterations x bins x states^2)
