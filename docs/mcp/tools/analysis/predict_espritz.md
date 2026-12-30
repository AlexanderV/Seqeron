# predict_espritz

ESpritz disorder predictor (D / N / X).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_espritz` |
| **Method ID** | `DisorderPredictor.PredictEspritz` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ESpritz (Walsh et al. 2012) per-residue disorder score: the mean over the ensemble of the flavour (D = DisProt, N = NMR, X = X-ray) of the BRNN 3.01 second-stage disorder probability, with the MobiDB-lite threshold of the flavour (D 0.5072, N 0.3089, X 0.1434) and the per-residue state (score > threshold). Needs the caller's copy of the ESpritz files (MobiDB-lite bin/ESpritz: model_definition/ensembleD|N|X, models, atchley; third-party, not bundled).

The ESpritz directory is read on the server from `espritzDirectory` or the `SEQERON_ESPRITZ_DATA` environment variable (the same directory `predict_mobidb_lite_consensus` uses). The residue encoding (one-hot in the order ACDEFGHIKLMNPQRSTVWY for 20-input networks, the five Atchley factors for 5-input networks, the zero vector for letters other than the 20 amino acids) is documented on `DisorderPredictor.EspritzResidueOrder`; the network arithmetic equals the BRNN 3.01 library compiled from source to 1e-9 (`espritz_driver_oracle.tsv`). The example uses the synthetic two-network ensemble of the test suite, not the licensed ESpritz models.

## Core Documentation Reference

- Source: [DisorderPredictor.Espritz.cs#L125](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Espritz.cs#L125)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence (case-insensitive); letters other than the 20 amino acids are encoded as zero vectors. |
| `flavor` | string | No (default D) | Flavour: D (default), N or X. |
| `espritzDirectory` | string or null | No | Server-side ESpritz directory; default: environment variable SEQERON_ESPRITZ_DATA. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `flavor` | string | Flavour used (D, N or X) |
| `scores` | number[] | Per-residue disorder score in [0,1] |
| `threshold` | number | MobiDB-lite threshold of the flavour |
| `states` | boolean[] | Per-residue disorder state (score above the threshold) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Unknown ESpritz flavor: use D, N or X |
| 1001 | ESpritz files are third-party licensed and not bundled: give espritzDirectory or set SEQERON_ESPRITZ_DATA |
| 1001 | ESpritz files not usable under the directory |

## Examples

### Example 1: Three residues (synthetic ESpritz-D ensemble of the test suite)

**Request:**
```json
{"sequence": "MKV", "flavor": "D", "espritzDirectory": "/opt/espritz"}
```

**Response:**
```json
{"flavor": "D", "scores": [0.46260686942992996, 0.4759613107100558, 0.4572431949850951], "threshold": 0.5072, "states": [false, false, false]}
```

## Performance

- **Time Complexity:** O(n) per network — one forward and one backward recurrent pass; the flavour ensemble has 5 to 10 networks

## See Also

- [predict_mobidb_lite_consensus](predict_mobidb_lite_consensus.md)
- [predict_disorder_metapredict](predict_disorder_metapredict.md)
- [predict_globplot](predict_globplot.md)
