# predict_iupred3_glob

IUPred3 Globular Domains.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_iupred3_glob` |
| **Method ID** | `DisorderPredictor.PredictIupred3Glob` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

IUPred3 glob mode: smoothed per-residue scores plus the globular domains of the unsmoothed glob profile (0-based inclusive). Needs the caller's licensed tables.

Domains are those of the unsmoothed glob profile (`iupred3_lib.py`). Example values are those of synthetic parameter tables.

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L1787](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L1787)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `smoothing` | string | No | Smoothing: None, Medium (default) or Strong. (default Medium) |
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
| 1001 | smoothing must be None, Medium or Strong |

## Examples

### Example 1: 19 residues (synthetic tables)

**Request:**
```json
{"sequence": "MDVFMKGLSKAKEGVVAAA", "parametersDirectory": "/opt/iupred2a/data"}
```

**Response:**
```json
{"scores": [0.4278896497230052, 0.43652784600422223, 0.4411069044659189, 0.443284689149464, 0.44422413172858566, 0.4446712813051407, 0.4450333542048839, 0.4454567837732383, 0.4459052701710648, 0.4462378301704313, 0.44628684695038323, 0.44593611989271276, 0.44519891437772857, 0.44429601158002563, 0.44373375826425476, 0.44438211658089233, 0.4475527138620104, 0.45507689241704563, 0.46938375932857], "domains": []}
```

## Performance

- **Time Complexity:** O(n * 100)

## See Also

- [predict_iupred2_glob](predict_iupred2_glob.md)
- [predict_iupred3](predict_iupred3.md)
