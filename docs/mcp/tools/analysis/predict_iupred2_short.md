# predict_iupred2_short

IUPred2 Short.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_iupred2_short` |
| **Method ID** | `DisorderPredictor.PredictIupred2Short` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

IUPred2 (short) per-residue disorder probability for short disordered segments (IUPred2A iupred2a_lib mode 'short': neighbourhood 1-25, padded smoothing). Needs the caller's licensed IUPred2A tables including iupred2_short_energy_matrix and short_histogram.

Short and glob modes need the two additional IUPred2A files `iupred2_short_energy_matrix` and `short_histogram`. Example values are those of the synthetic parameter tables of the library tests (the licensed tables cannot be committed); the example's directory is a placeholder.

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L1366](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L1366)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `parametersDirectory` | string or null | No | Server-side IUPred2A install or data directory (iupred2_long_energy_matrix, long_histogram, anchor2_energy_matrix, anchor2_interface_comp; for short/glob/IUPred3 also iupred2_short_energy_matrix and short_histogram); default: environment variable SEQERON_IUPRED2A_DATA. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Per-residue score |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | The IUPred2A parameter tables are licensed and not bundled: give parametersDirectory or set SEQERON_IUPRED2A_DATA |
| 1001 | IUPred2A parameter tables not found under the directory |
| 1001 | The IUPred2 short energy matrix and short histogram are not loaded |

## Examples

### Example 1: Two residues (synthetic tables)

**Request:**
```json
{"sequence": "PE", "parametersDirectory": "/opt/iupred2a/data"}
```

**Response:**
```json
{"scores": [1, 1]}
```

## Performance

- **Time Complexity:** O(n * 25)

## See Also

- [predict_iupred2_long](predict_iupred2_long.md)
- [predict_iupred2_glob](predict_iupred2_glob.md)
- [predict_iupred3](predict_iupred3.md)
