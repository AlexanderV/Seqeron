# predict_iupred3_redox

IUPred3 Redox-Sensitive Regions.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_iupred3_redox` |
| **Method ID** | `DisorderPredictor.PredictIupred3Redox` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

IUPred3 redox mode: the long-disorder profile with cysteines read as serine (reduced state) and the redox-sensitive regions where that profile exceeds the oxidised profile (0-based inclusive). Needs the caller's licensed tables.

The redox profile is the long profile with C read as S (`iupred_redox`); regions are `get_redox_regions` of the redox and native profiles. Example values are those of synthetic parameter tables.

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L1806](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L1806)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `parametersDirectory` | string or null | No | Server-side IUPred2A install or data directory (iupred2_long_energy_matrix, long_histogram, anchor2_energy_matrix, anchor2_interface_comp; for short/glob/IUPred3 also iupred2_short_energy_matrix and short_histogram); default: environment variable SEQERON_IUPRED2A_DATA. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `redoxScores` | number[] | Redox (reduced-state) disorder profile |
| `regions` | object[] | Redox-sensitive regions, 0-based inclusive |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | The IUPred2A parameter tables are licensed and not bundled: give parametersDirectory or set SEQERON_IUPRED2A_DATA |
| 1001 | IUPred2A parameter tables not found under the directory |

## Examples

### Example 1: 19 residues without cysteines (synthetic tables)

**Request:**
```json
{"sequence": "MDVFMKGLSKAKEGVVAAA", "parametersDirectory": "/opt/iupred2a/data"}
```

**Response:**
```json
{"redoxScores": [0.4478002143232994, 0.4393062404907874, 0.4337421332781328, 0.43085322823313055, 0.43029583374851926, 0.4316561779326937, 0.43446935548041715, 0.43823827454353287, 0.44245260360167754, 0.44660771833299195, 0.4502236484848347, 0.452864024744493, 0.4541550256098963, 0.4538043242603273, 0.45162003542713464, 0.44752966226444557, 0.4415990432198771, 0.4340512989052494, 0.42528577896729713], "regions": []}
```

## Performance

- **Time Complexity:** O(n * 100)

## See Also

- [predict_iupred3](predict_iupred3.md)
