# predict_morfchibi

MoRFchibi 2.0.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_morfchibi` |
| **Method ID** | `DisorderPredictor.PredictMoRFchibi` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MoRFchibi 2.0 (MC2, Malhis & Gsponer) per-residue MoRF propensity: ensemble of four convolutional networks with prior correction and 5-point smoothing, evaluated in single precision as the PyTorch reference. Needs the caller's clone of github.com/NawarMalhis/MC2 (Models/MM0-3.cnn, Stuff/P.tsv, LNPPI.tsv, priors.tsv; no licence, not bundled).

The weights `Models/MM0.cnn`..`MM3.cnn` and the tables `Stuff/P.tsv`, `LNPPI.tsv`, `priors.tsv` of github.com/NawarMalhis/MC2 (no licence, 29 MB) are read on the server from `parametersDirectory` or the `SEQERON_MC2_DATA` environment variable. On the real MC2 files the scores equal the PyTorch reference to 5e-7 (single precision). The example uses the synthetic MC2 files of the test suite (the same oracle row as `DisorderPredictor_MoRFchibi_Tests`, not the real weights).

## Core Documentation Reference

- Source: [DisorderPredictor.MoRFchibi.cs#L179](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.MoRFchibi.cs#L179)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence; the first residue must be a standard amino acid. |
| `parametersDirectory` | string or null | No | Server-side MC2 directory; default: environment variable SEQERON_MC2_DATA. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Per-residue score |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | MoRFchibi 2.0 parameters is third-party licensed and not bundled: give parametersDirectory or set SEQERON_MC2_DATA |
| 1001 | MoRFchibi 2.0 parameters not usable under the directory |
| 1001 | The first residue must be one of the 20 standard amino acids |
## Examples

### Example 1: Ten residues (synthetic MC2 files)

**Request:**
```json
{"sequence": "ACDEFGHIKL", "parametersDirectory": "/opt/MC2"}
```

**Response:**
```json
{"scores": [0.732239842414856, 0.7292491793632507, 0.7714518308639526, 0.8418938517570496, 0.7928290367126465, 0.7592204809188843, 0.8253244161605835, 0.7976164817810059, 0.7416691780090332, 0.7514374852180481]}
```

## Performance

- **Time Complexity:** O(n) — about 12 million multiply-adds per window of 10 residues and model, so a few seconds for a protein of 400 residues

## See Also

- [predict_morfs](predict_morfs.md)
- [predict_morfs_anchor2](predict_morfs_anchor2.md)
