# predict_plddt

metapredict predicted-pLDDT regressor.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_plddt` |
| **Method ID** | `DisorderPredictor.PredictPlddt` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

metapredict `predict_pLDDT`: per-residue predicted AlphaFold2 pLDDT from sequence (one-hot bidirectional LSTM regressor: V1 "alphaPredict" hidden 100 x 2 layers, V2 hidden 29 x 1 layer + LayerNorm, trained on AlphaFold2 pLDDT), on the 0-100 scale by default and clipped to [0, 100]; `returnDecimals` gives the 0-1 fraction, `asDisorderScore` the rescaled inverse `1 - (pLDDT/100 - plddtBase) / (plddtTop - plddtBase)` clipped to [0, 1] (metapredict `return_as_disorder_score`, defaults 0.35 / 0.95).

The network file (V1 `alpha_fold_networkV7_hs100_nL2_200e_all_prot.pt`, V2 `epoch019_val_loss1477.45.ckpt` of `metapredict/backend/ppLDDT/networks/` in the PyPI package `metapredict` 3.1.1, MIT) is read on the server from `networkPath` or the `SEQERON_METAPREDICT_DATA` environment variable. The package licence is MIT, but the networks were trained on AlphaFold2 outputs, so the weights are not redistributed here. The example uses the synthetic V2 network of the test suite (oracle row `short` / `V2` / `default` of the unmodified `predict_pLDDT`), not the real weights.

## Core Documentation Reference

- Source: [DisorderPredictor.Metapredict.cs#L311](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Metapredict.cs#L311)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence of the 20 standard amino acids (case-insensitive). |
| `version` | string | No | Network generation: V1 or V2 (default). |
| `networkPath` | string or null | No | Server-side path to the network file, or to a directory holding it; default: environment variable SEQERON_METAPREDICT_DATA. |
| `returnDecimals` | boolean | No | Return the 0-1 fraction instead of the 0-100 pLDDT scale. |
| `asDisorderScore` | boolean | No | Return the disorder score derived from pLDDT (implies returnDecimals). |
| `plddtBase` | number | No | pLDDT fraction mapped to disorder 1 (default 0.35). |
| `plddtTop` | number | No | pLDDT fraction mapped to disorder 0 (default 0.95). |
| `normalized` | boolean | No | Clip to the valid range as metapredict does (default); false returns the unclipped values. |
| `roundValues` | boolean | No | Round to 4 decimals in single precision as metapredict's default (default false: full precision). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Per-residue values |
| `scale` | string | `pLDDT 0-100`, `pLDDT fraction 0-1` or `disorder score 0-1` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Unknown pLDDT network version: use V1 or V2 |
| 1001 | metapredict pLDDT network is third-party licensed and not bundled: give networkPath or set SEQERON_METAPREDICT_DATA |
| 1001 | metapredict pLDDT network not usable under the path |
| 1001 | plddtTop must be greater than plddtBase |
| 1001 | Invalid amino acid detected |

## Examples

### Example 1: Four residues (synthetic V2 network), rounded as metapredict

**Request:**
```json
{"sequence": "GSAK", "version": "V2", "networkPath": "/opt/metapredict/networks", "roundValues": true}
```

**Response:**
```json
{"scores": [50.0122, 0, 0, 0], "scale": "pLDDT 0-100"}
```

## Performance

- **Time Complexity:** O(n) - a few thousand multiply-adds per residue for V1 (hidden 100, two layers, both directions), far fewer for V2

## See Also

- [predict_disorder_metapredict](predict_disorder_metapredict.md)
- [predict_disorder_domains](predict_disorder_domains.md)
