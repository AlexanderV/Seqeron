# predict_iupred1

IUPred 1.0 (MobiDB-lite member).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_iupred1` |
| **Method ID** | `DisorderPredictor.PredictIupred1` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

IUPred 1.0 long or short as run by MobiDB-lite (iupred_string), 4-decimal scores. Needs the caller's IUPred 1.0 files ss, histo, ss_casp, histo_casp (e.g. MobiDB-lite bin/IUPred; academic licence, not bundled).

Files: `ss`, `histo`, `ss_casp`, `histo_casp` of IUPred 1.0 (found in the MobiDB-lite repository under `bin/IUPred`; academic licence, not bundled), read on the server from `parametersDirectory` or `SEQERON_IUPRED1_DATA`. Example values are those of synthetic files with the same format, equal to the `iupred_string` program run on them; on the real files the difference is 0.

## Core Documentation Reference

- Source: [DisorderPredictor.MobiDbLiteMembers.cs#L315](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.MobiDbLiteMembers.cs#L315)
- Algorithm: [Disordered_Region_Detection.md](../../../algorithms/ProteinPred/Disordered_Region_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |
| `shortMode` | boolean | No | Use the short variant (default false = long). (default false) |
| `parametersDirectory` | string or null | No | Server-side IUPred 1.0 directory; default: environment variable SEQERON_IUPRED1_DATA. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Per-residue score |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | IUPred 1.0 files is third-party licensed and not bundled: give parametersDirectory or set SEQERON_IUPRED1_DATA |
| 1001 | IUPred 1.0 files not usable under the directory |

## Examples

### Example 1: Ten residues (synthetic IUPred 1.0 files)

**Request:**
```json
{"sequence": "MKVLAAGIVG", "parametersDirectory": "/opt/mobidb-lite/bin/IUPred"}
```

**Response:**
```json
{"scores": [0.6226, 0.6226, 0.6226, 0.6226, 0.6226, 0.6226, 0.6226, 0.6226, 0.6226, 0.6226]}
```

## Performance

- **Time Complexity:** O(n * 100)

## See Also

- [predict_mobidb_lite_consensus](predict_mobidb_lite_consensus.md)
- [predict_iupred2_long](predict_iupred2_long.md)
