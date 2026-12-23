# predict_morfs_anchor2

Disordered binding regions from ANCHOR2.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_morfs_anchor2` |
| **Method ID** | `DisorderPredictor.PredictMoRFsAnchor2` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Disordered binding regions: maximal runs with ANCHOR2 probability > 0.5 (0-based inclusive; score = mean probability). Needs the caller's licensed IUPred2A parameter tables.

Example values are those of the synthetic parameter tables of the library tests (the licensed IUPred2A tables cannot be committed); real values depend on your tables (the example's directory is a placeholder). The tables are read on the server from `parametersDirectory` or the `SEQERON_IUPRED2A_DATA` environment variable.

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L1624](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L1624)
- Algorithm: [MoRF_Prediction.md](../../../algorithms/ProteinPred/MoRF_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `parametersDirectory` | string or null | No | Server-side IUPred2A install or data directory (iupred2_long_energy_matrix, long_histogram, anchor2_energy_matrix, anchor2_interface_comp; for short/glob/IUPred3 also iupred2_short_energy_matrix and short_histogram); default: environment variable SEQERON_IUPRED2A_DATA. |
| `minLength` | integer | No | Minimum reported run length (default 1; ANCHOR2 publishes no length filter). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] | Regions `{ start, end, score }`, 0-based inclusive; score = mean ANCHOR2 probability |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | The IUPred2A parameter tables are licensed and not bundled: give parametersDirectory or set SEQERON_IUPRED2A_DATA |
| 1001 | IUPred2A parameter tables not found under the directory |
| 1001 | minLength must be >= 1 |

## Examples

### Example 1: alpha-synuclein (synthetic tables)

**Request:**
```json
{"sequence": "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA", "parametersDirectory": "/opt/iupred2a/data"}
```

**Response:**
```json
{"items": [{"start": 107, "end": 128, "score": 0.5739526073539083}]}
```

## Performance

- **Time Complexity:** O(n * 100)

## See Also

- [predict_anchor2](predict_anchor2.md)
- [predict_morfs](predict_morfs.md)
