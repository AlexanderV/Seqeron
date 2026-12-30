# predict_dynamine

DynaMine protein dynamics predictor.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_dynamine` |
| **Method ID** | `DisorderPredictor.PredictDynaMine` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

DynaMine (Cilia et al. 2013, 2014): backbone and side-chain S2 order parameters (rigid > 0.8, flexible < 0.69 for the backbone; low values mark disorder) and the PPII, coil, sheet and helix propensities of every residue from the sequence alone, as the additive window models (bias + per-offset, per-amino-acid corrections) of the b2bTools 3.0.9 wheel. The window follows the reference (more than 51 residues: 51; 25-51: 25; 19-24: 19; otherwise the largest odd size up to the length; fewer than 5 residues: no prediction). type: all (default), backbone, sidechain, ppII, coil, sheet or helix.

The values equal `DynaMine.predictSeqs` of the unmodified b2bTools 3.0.9 `Predictor.py` to 1e-12 on 16 sequences (lengths 4-300, lower case, B/Z/U/O/J/*/- characters) x 6 prediction types (`dynamine_oracle.tsv`). The model tables are the wheel's own pickled models (GPL-3 data; see `Resources/DynaMine/NOTICE.md`).

## Core Documentation Reference

- Source: [DisorderPredictor.DynaMine.cs#L108](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.DynaMine.cs#L108)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence of at least 5 residues (whitespace skipped, upper-cased; characters other than the 20 amino acids count as the unknown residue X). |
| `type` | string | No | Prediction type: all (default), backbone, sidechain, ppII, coil, sheet or helix. |
| `forceWindow` | integer | No | Window size instead of the automatic one (a size of the model table, e.g. 5-25 odd, 38 for ppII/coil/sheet/helix, 51). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `tracks` | DynaMineTrackItem[] | One track per requested type: `type`, `window` (model window used) and `values` (one number per residue) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | DynaMine predicts nothing for fewer than 5 residues |
| 1001 | Unknown type: use all, backbone, sidechain, ppII, coil, sheet or helix |
| 1001 | DynaMine has no model for the forced window |

## Examples

### Example 1: Five residues, backbone S2

**Request:**
```json
{"sequence": "MKTAY", "type": "backbone"}
```

**Response:**
```json
{"tracks": [{"type": "Backbone", "window": 5, "values": [0.7742000000000001, 0.7765000000000001, 0.7796000000000001, 0.8226, 0.8248]}]}
```

## Performance

- **Time Complexity:** O(n x window) per type

## See Also

- [predict_disorder](predict_disorder.md)
- [predict_ronn](predict_ronn.md)
- [predict_isunstruct](predict_isunstruct.md)
