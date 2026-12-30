# predict_metapredict_all

metapredict predict_all (V1-V3 disorder + V1-V2 pLDDT).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_metapredict_all` |
| **Method ID** | `DisorderPredictor.PredictMetapredictAll` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

metapredict predict_all: the disorder networks V1, V2 and V3 and the pLDDT regressors V1 and V2 (0-1 fractions) of one sequence in one call, clipped and rounded to 4 decimals in single precision as the reference. Needs the caller's metapredict installation or checkout root (all five network files: backend/networks and backend/ppLDDT/networks; the weights are not bundled).

Equals the unmodified `metapredict.meta.predict_all` (metapredict 3.1.1) on the synthetic seeded networks of the test suite (`metapredict_synth_all_oracle.tsv`, 8 sequences, 1.1e-4 for the float32 rounding step). The example uses the synthetic networks, not the real weights.

## Core Documentation Reference

- Source: [DisorderPredictor.Metapredict.Batch.cs#L67](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Metapredict.Batch.cs#L67)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence of the 20 standard amino acids (case-insensitive). |
| `networkPath` | string or null | No | Server-side path to a metapredict install / checkout root (or a directory holding the five network files); default: environment variable SEQERON_METAPREDICT_DATA. |
| `roundValues` | boolean | No | Round to 4 decimals as metapredict does (default); false returns full precision. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `plddtV1` | number[] | pLDDT V1 (0-1) |
| `plddtV2` | number[] | pLDDT V2 (0-1) |
| `disorderV1` | number[] | Disorder V1 |
| `disorderV2` | number[] | Disorder V2 |
| `disorderV3` | number[] | Disorder V3 |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | metapredict networks is third-party licensed and not bundled: give networkPath or set SEQERON_METAPREDICT_DATA |
| 1001 | metapredict networks not usable under the path |
| 1001 | Invalid amino acid detected |

## Examples

### Example 1: Four residues (synthetic networks of the test suite)

**Request:**
```json
{"sequence": "GSAK", "networkPath": "/opt/metapredict"}
```

**Response:**
```json
{"plddtV1": [0.5244, 0, 0.1205, 0], "plddtV2": [0.5001, 0, 0, 0], "disorderV1": [0, 0, 0.6328, 0], "disorderV2": [0, 0, 0.0872, 0.0029], "disorderV3": [0, 0, 0, 0]}
```

## Performance

- **Time Complexity:** O(n) per network, five networks

## See Also

- [predict_disorder_metapredict](predict_disorder_metapredict.md)
- [predict_plddt](predict_plddt.md)
- [percent_disorder](percent_disorder.md)
