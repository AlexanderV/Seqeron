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

Baum-Welch training of the multivariate-Bernoulli HMM with ChromHMM's defaults: information-gain initialisation, seed 999 visiting order, incremental EM, 200 iterations, convergence 0.001, emission state ordering, transition elimination below 1e-8. `random` replicates `java.util.Random`; `load` smooths a supplied model. Parameters agree with ChromHMM.jar v1.28 to 1e-9 on ten option sets. One matrix corresponds to one ChromHMM binary file; pass them in ordinal file-name order to reproduce the jar. The jar options `-e`, `-t`, `-n`, `-scalebeta` (with `-many`-style scaling) and `-nopseudolast` are the parameters `loadSmoothEmission`, `loadSmoothTransition`, `sequencesPerIteration`, `scaleBeta`/`scaleEmissions` and `noPseudocountForLastMark`.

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
| `loadSmoothEmission` | number | No | Emission smoothing of a loaded model (-e; initialization 'load') |
| `loadSmoothTransition` | number | No | Transition smoothing of a loaded model (-t; initialization 'load') |
| `sequencesPerIteration` | integer | No | Sequences sampled for the information initialisation and each standard-EM pass (-n; 0 = all) |
| `noPseudocountForLastMark` | boolean | No | With pseudocounts: none for the initial probabilities and the last mark (-nopseudolast) |
| `scaleEmissions` | boolean | No | Rescale emission products mark by mark (-many; very many marks) |
| `scaleBeta` | boolean | No | Normalise the backward variables and floor alpha/beta (-scalebeta) |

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

**Response** (`model` is ChromHMM model file text):
```json
{"model": "2\t2\tE\t-1.3862943613404384\t6\nprobinit\t1\t1.7351784435249117E-81\nprobinit\t2\t1\ntransitionprobs\t1\t1\t1\ntransitionprobs\t1\t2\t0\ntransitionprobs\t2\t1\t0.5\ntransitionprobs\t2\t2\t0.5\nemissionprobs\t1\t0\tH3K4me3\t0\t1\nemissionprobs\t1\t0\tH3K4me3\t1\t3.0400854591330825E-21\nemissionprobs\t1\t1\tH3K36me3\t0\t3.0400854591330825E-21\nemissionprobs\t1\t1\tH3K36me3\t1\t1\nemissionprobs\t2\t0\tH3K4me3\t0\t4.470130774978656E-143\nemissionprobs\t2\t0\tH3K4me3\t1\t1\nemissionprobs\t2\t1\tH3K36me3\t0\t1\nemissionprobs\t2\t1\tH3K36me3\t1\t4.470130774978656E-143\n", "marks": ["H3K4m ...
```

## Performance

- **Time Complexity:** O(iterations x bins x states^2)
