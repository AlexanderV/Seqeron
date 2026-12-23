# coiled_coil_profile

COILS score, probability and heptad position of every residue.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `coiled_coil_profile` |
| **Method ID** | `ProteinMotifFinder.PredictCoiledCoilProfile` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The per-residue output of the `ncoils` program (COILS, Lupas et al. 1991) behind
[predict_coiled_coils](predict_coiled_coils.md). Use it to plot the prediction, to try other thresholds, or to read the
heptad register: positions `a` and `d` form the hydrophobic core.

`score` is the highest score of the windows that contain the residue, `probability` the chance that a residue with this
score is in a coiled coil. `heptadPosition` is the position in the best-scoring window. It is `x`, with score 0, when no
window scores the residue: in a sequence shorter than the window, and for letters other than the 20 amino acids. Method and
error rates: [Coiled_Coil_Prediction.md](../../../algorithms/ProteinMotif/Coiled_Coil_Prediction.md).

## Core Documentation Reference

- Source: [ProteinMotifFinder.CoiledCoils.cs#L227](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.CoiledCoils.cs#L227)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `windowSize` | integer | No | 14, 21 or 28 (default 28) |
| `matrix` | string | No | `MTIDK` (default) or `MTK` (the 1991 paper) |
| `weightCorePositions` | boolean | No | Weight positions a and d 2.5 times (default false) |
| `scoreAllRegisters` | boolean | No | Score each window in all seven registers, as EMBOSS pepcoil (default false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | One entry per residue: `{ position, heptadPosition, score, probability }`; `position` is 0-based, `heptadPosition` is `a`-`g` or `x` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Window size must be 14, 21 or 28 |
| 1003 | Matrix must be 'MTIDK' or 'MTK' |

## Examples

### Example 1: GCN4 leucine zipper

**User Prompt:**
> Show the heptad register of the GCN4 leucine zipper.

**Expected Tool Call:**
```json
{
  "tool": "coiled_coil_profile",
  "arguments": { "proteinSequence": "RMKQLEDKVEELLSKNYHLENEVARLKKLVGER" }
}
```

**Response:**
```json
{
  "items": [
    { "position": 0, "heptadPosition": "a", "score": 0.8205499584119218, "probability": 2.8795157786475027e-07 },
    { "position": 1, "heptadPosition": "a", "score": 1.7584299834542703, "probability": 0.9999775069245125 },
    { "position": 2, "heptadPosition": "b", "score": 1.7584299834542703, "probability": 0.9999775069245125 }
  ]
}
```
First 3 of 33 residues. `ncoils -win 28` prints 0.821, 1.758 and 1.758.

### Example 2: Shorter than the window

**User Prompt:**
> Profile a single heptad.

**Expected Tool Call:**
```json
{
  "tool": "coiled_coil_profile",
  "arguments": { "proteinSequence": "LEALEKK" }
}
```

**Response:**
```json
{
  "items": [
    { "position": 0, "heptadPosition": "x", "score": 0, "probability": 4.681764763940933E-17 },
    { "position": 1, "heptadPosition": "x", "score": 0, "probability": 4.681764763940933E-17 },
    { "position": 2, "heptadPosition": "x", "score": 0, "probability": 4.681764763940933E-17 },
    { "position": 3, "heptadPosition": "x", "score": 0, "probability": 4.681764763940933E-17 },
    { "position": 4, "heptadPosition": "x", "score": 0, "probability": 4.681764763940933E-17 },
    { "position": 5, "heptadPosition": "x", "score": 0, "probability": 4.681764763940933E-17 },
    { "position": 6, "heptadPosition": "x", "score": 0, "probability": 4.681764763940933E-17 }
  ]
}
```
No residue has a score; the probability is P(0) of the score distributions (window 28). `ncoils -win 28` prints 0.000.

## Performance

- **Time Complexity:** O(n · windowSize), 7 times that with `scoreAllRegisters`.
- **Space Complexity:** O(n).

## See Also

- [predict_coiled_coils](predict_coiled_coils.md) — regions above a probability threshold
