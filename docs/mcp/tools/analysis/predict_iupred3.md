# predict_iupred3

IUPred3.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_iupred3` |
| **Method ID** | `DisorderPredictor.PredictIupred3` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

IUPred3 (Erdos & Dosztanyi 2021) per-residue disorder probability: mode Long, Short or Glob, post-smoothing None, Medium (Savitzky-Golay window 19, order 5; the server default) or Strong (moving average 11). Needs the caller's licensed IUPred2A/IUPred3 tables.

Smoothing `Medium` is `scipy.signal.savgol_filter(x, 19, 5)` (the IUPred3 server default), `Strong` a moving average of 11; `Medium` needs at least 19 residues (scipy raises below the window), `Strong` and `None` have no length limit. Parity with the live IUPred3 server (long, short and glob, TP53) is 2e-13. Example values are those of synthetic parameter tables.

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L1761](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L1761)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `mode` | string | No | Mode: Long (default), Short or Glob. (default Long) |
| `smoothing` | string | No | Smoothing: None, Medium (default) or Strong. (default Medium) |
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
| 1001 | mode must be Long, Short or Glob |
| 1001 | smoothing must be None, Medium or Strong |
| 1001 | Savitzky-Golay smoothing (IUPred3 medium) needs at least 19 residues |

## Examples

### Example 1: 19 residues, Long/Medium (synthetic tables)

**Request:**
```json
{"sequence": "MDVFMKGLSKAKEGVVAAA", "parametersDirectory": "/opt/iupred2a/data"}
```

**Response:**
```json
{"scores": [0.4478002143232994, 0.4393062404907874, 0.4337421332781328, 0.43085322823313055, 0.43029583374851926, 0.4316561779326937, 0.43446935548041715, 0.43823827454353287, 0.44245260360167754, 0.44660771833299195, 0.4502236484848347, 0.452864024744493, 0.4541550256098963, 0.4538043242603273, 0.45162003542713464, 0.44752966226444557, 0.4415990432198771, 0.4340512989052494, 0.42528577896729713]}
```

## Performance

- **Time Complexity:** O(n * 100) (+ O(n * 19) for the Savitzky-Golay smoothing)

## See Also

- [predict_iupred2_long](predict_iupred2_long.md)
- [predict_iupred3_glob](predict_iupred3_glob.md)
- [predict_iupred3_redox](predict_iupred3_redox.md)
