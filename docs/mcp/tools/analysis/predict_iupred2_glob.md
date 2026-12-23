# predict_iupred2_glob

IUPred2 Globular Domains.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_iupred2_glob` |
| **Method ID** | `DisorderPredictor.PredictIupred2Glob` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

IUPred2 'glob' mode: per-residue disorder probability plus the globular domains (smoothed energy > 0.3, merged across gaps < 45, length >= 35; 0-based inclusive). Needs the caller's licensed IUPred2A tables.

Domains follow `iupred2a_lib.py` (smoothed energy > 0.3, merged across gaps < 45, length >= 35). Example values are those of the synthetic parameter tables of the library tests.

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L1386](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L1386)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `parametersDirectory` | string or null | No | Server-side IUPred2A install or data directory (iupred2_long_energy_matrix, long_histogram, anchor2_energy_matrix, anchor2_interface_comp; for short/glob/IUPred3 also iupred2_short_energy_matrix and short_histogram); default: environment variable SEQERON_IUPRED2A_DATA. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Per-residue disorder probability |
| `domains` | object[] | Globular domains, 0-based inclusive |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | The IUPred2A parameter tables are licensed and not bundled: give parametersDirectory or set SEQERON_IUPRED2A_DATA |
| 1001 | IUPred2A parameter tables not found under the directory |
| 1001 | The IUPred2 short energy matrix and short histogram are not loaded |

## Examples

### Example 1: Two residues, no domain (synthetic tables)

**Request:**
```json
{"sequence": "PE", "parametersDirectory": "/opt/iupred2a/data"}
```

**Response:**
```json
{"scores": [0.4957983193277311, 0.4957983193277311], "domains": []}
```

## Performance

- **Time Complexity:** O(n * 100)

## See Also

- [predict_iupred2_short](predict_iupred2_short.md)
- [predict_iupred3_glob](predict_iupred3_glob.md)
