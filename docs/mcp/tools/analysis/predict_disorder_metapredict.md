# predict_disorder_metapredict

metapredict BiLSTM disorder predictor.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_disorder_metapredict` |
| **Method ID** | `DisorderPredictor.PredictMetapredict` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

metapredict (Emenecker, Griffith & Holehouse 2021; V2 2022; V3 2024) per-residue consensus-disorder score: one-hot bidirectional LSTM (V1 5x1, V2 10x2, V3 52x2 + LayerNorm) with a linear read-out, clipped to [0,1] (higher = more disordered; default thresholds V1 0.42, V2/V3 0.5). Needs the caller's network file from the metapredict PyPI package (metapredict/backend/networks; the weights are not bundled).

The network file (V1 `meta_predict_disorder_100e_v1.pt`, V2 `metameta_2_7_22_nl2_hs20_b32_V3.pt`, V3 `epoch099_val_loss1107.08.ckpt` of the PyPI package `metapredict` 3.1.1, MIT) is read on the server from `networkPath` or the `SEQERON_METAPREDICT_DATA` environment variable. The package licence is MIT, but the networks were trained on labels derived from third-party predictors and AlphaFold, so the weights are not redistributed here. On the real V1/V2/V3 files the scores equal the PyTorch reference (`metapredict.backend.architectures`) to 2.5e-7. The example uses the synthetic V2 network of the test suite (the oracle row `short` / `V2` of `DisorderPredictor_Metapredict_Tests`), not the real weights.

## Core Documentation Reference

- Source: [DisorderPredictor.Metapredict.cs#L285](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Metapredict.cs#L233)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence of the 20 standard amino acids (case-insensitive). |
| `version` | string | No | Network generation: V1, V2 or V3 (default). |
| `networkPath` | string or null | No | Server-side path to the network file, or to a directory holding it; default: environment variable SEQERON_METAPREDICT_DATA. |
| `normalized` | boolean | No | Clip the scores to [0,1] as metapredict does (default); false returns the raw regression output. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Per-residue disorder score |
| `defaultThreshold` | number | Published default threshold of the generation (V1 0.42, V2/V3 0.5) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Unknown metapredict version: use V1, V2 or V3 |
| 1001 | metapredict network is third-party licensed and not bundled: give networkPath or set SEQERON_METAPREDICT_DATA |
| 1001 | metapredict network not usable under the path |
| 1001 | Invalid amino acid detected |

## Examples

### Example 1: Four residues (synthetic V2 network)

**Request:**
```json
{"sequence": "GSAK", "version": "V2", "networkPath": "/opt/metapredict/networks"}
```

**Response:**
```json
{"scores": [0, 0, 0.0871515572, 0.00294813514], "defaultThreshold": 0.5}
```

## Performance

- **Time Complexity:** O(n) — a few thousand multiply-adds per residue for V3 (hidden 52, two layers, both directions)

## See Also

- [predict_disorder_domains](predict_disorder_domains.md)
- [predict_plddt](predict_plddt.md)
- [predict_morfchibi](predict_morfchibi.md)
- [predict_disorder](predict_disorder.md)
