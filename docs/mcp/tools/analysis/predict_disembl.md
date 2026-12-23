# predict_disembl

DisEMBL (MobiDB-lite members).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_disembl` |
| **Method ID** | `DisorderPredictor.PredictDisEmbl` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

DisEMBL 1.4 hot loops and REM465 scores as run by MobiDB-lite (neural networks + Savitzky-Golay 8, clipped at 0). Needs the caller's DisEMBL source headers russel.h, bfactor.h, missing.h (GPL, not bundled).

Weights are parsed from the DisEMBL 1.4 C headers `russel.h`, `bfactor.h`, `missing.h` (GPL source, not bundled), read on the server from `parametersDirectory` or `SEQERON_DISEMBL_DATA`. Example values are those of synthetic weight headers, equal to the compiled `disembl.c` run on them; on the real headers the difference is 0.

## Core Documentation Reference

- Source: [DisorderPredictor.MobiDbLiteMembers.cs#L470](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.MobiDbLiteMembers.cs#L470)
- Algorithm: [Disordered_Region_Detection.md](../../../algorithms/ProteinPred/Disordered_Region_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `parametersDirectory` | string or null | No | Server-side DisEMBL source directory; default: environment variable SEQERON_DISEMBL_DATA. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `hotLoops` | number[] | DisEMBL hot-loops score |
| `remark465` | number[] | DisEMBL REM465 score |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | DisEMBL headers is third-party licensed and not bundled: give parametersDirectory or set SEQERON_DISEMBL_DATA |
| 1001 | DisEMBL headers not usable under the directory |

## Examples

### Example 1: Ten residues (synthetic DisEMBL weights)

**Request:**
```json
{"sequence": "MKVLAAGIVG", "parametersDirectory": "/opt/DisEMBL-1.4/"}
```

**Response:**
```json
{"hotLoops": [0.260411, 0.266665, 0.261669, 0.257689, 0.25547, 0.247609, 0.234266, 0.243349, 0.234216, 0.226163], "remark465": [0.488903, 0.476034, 0.442559, 0.447852, 0.451922, 0.430454, 0.483543, 0.498609, 0.540056, 0.563655]}
```

## Performance

- **Time Complexity:** O(n)

## See Also

- [predict_mobidb_lite_consensus](predict_mobidb_lite_consensus.md)
