# predict_globplot

GlobPlot.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_globplot` |
| **Method ID** | `DisorderPredictor.PredictGlobPlot` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

GlobPlot (Linding 2003) disorder score as run by MobiDB-lite: Russell/Linding propensity running sum differentiated by a TISEAN Savitzky-Golay filter (+-10); positive = disorder. Empty scores for a 1-residue sequence.

Parity with the MobiDB-lite `globplot.py` + TISEAN `sav_gol` pipeline is exact on the real programs (max difference 0). Example values are those of that reference.

## Core Documentation Reference

- Source: [DisorderPredictor.MobiDbLiteMembers.cs#L154](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.MobiDbLiteMembers.cs#L154)
- Algorithm: [Disordered_Region_Detection.md](../../../algorithms/ProteinPred/Disordered_Region_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Per-residue score |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Examples

### Example 1: Three residues

**Request:**
```json
{"sequence": "MKV"}
```

**Response:**
```json
{"scores": [-0.050046144810806506, -0.19308741711759747, -0.19308741711759747]}
```

## Performance

- **Time Complexity:** O(n)

## See Also

- [predict_mobidb_lite_consensus](predict_mobidb_lite_consensus.md)
