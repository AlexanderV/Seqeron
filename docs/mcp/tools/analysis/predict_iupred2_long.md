# predict_iupred2_long

IUPred2 (long) disorder probabilities.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_iupred2_long` |
| **Method ID** | `DisorderPredictor.PredictIupred2Long` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

IUPred2 (long) per-residue disorder probability (energy estimation, IUPred2A iupred2a_lib). Needs the caller's licensed IUPred2A parameter tables.

Example values are those of the synthetic parameter tables of the library tests (the licensed IUPred2A tables cannot be committed); real values depend on your tables (the example's directory is a placeholder). The tables are read on the server from `parametersDirectory` or the `SEQERON_IUPRED2A_DATA` environment variable.

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L1344](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L1344)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `parametersDirectory` | string or null | No | Server-side IUPred2A install or data directory (iupred2_long_energy_matrix, long_histogram, anchor2_energy_matrix, anchor2_interface_comp; for short/glob/IUPred3 also iupred2_short_energy_matrix and short_histogram); default: environment variable SEQERON_IUPRED2A_DATA. |
| `newSmoothing` | boolean | No | IUPred2A new_smoothing: an extra +-15 residue moving average of the energy profile (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Per-residue disorder probability |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | The IUPred2A parameter tables are licensed and not bundled: give parametersDirectory or set SEQERON_IUPRED2A_DATA |
| 1001 | IUPred2A parameter tables not found under the directory |

## Examples

### Example 1: Two residues (synthetic tables)

**Request:**
```json
{"sequence": "PE", "parametersDirectory": "/opt/iupred2a/data"}
```

**Response:**
```json
{"scores": [0.4957983193277311, 0.4957983193277311]}
```

## Performance

- **Time Complexity:** O(n * 100)

## See Also

- [predict_iupred2_short](predict_iupred2_short.md)
- [predict_iupred2_glob](predict_iupred2_glob.md)
- [predict_iupred3](predict_iupred3.md)
- [predict_anchor2](predict_anchor2.md)
- [predict_disorder](predict_disorder.md)
