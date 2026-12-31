# predict_disomine

DisoMine (b2bTools).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_disomine` |
| **Method ID** | `DisorderPredictor.PredictDisoMine` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

DisoMine (Orlando et al. 2022) per-residue disorder probability: for every residue the 54 values of a +-4 window of DynaMine backbone and side-chain, EFoldMine and PSIPRED (single sequence) features through the bidirectional GRU of the b2bTools 3.0.9 wheel, clipped to [0,1] (higher = more disordered). At least 20 letters A-Z. The network and EFoldMine tables are bundled (GPL-3); PSIPRED needs the caller's data/ directory (weights.dat, .dat2, .dat3, weights_p2.dat).

The window is zero-padded at both ends; the recurrent network (GRU 54 -> 30 per direction with the stored initial states, MaxPool of adjacent output pairs, 30-30-1 dense head) is evaluated in double precision and equals the wheel's float32 PyTorch model to 5e-6 (`disomine_oracle.tsv`: unmodified wheel Python with the PSIPRED programs compiled from the public source in place of the wheel's binaries, synthetic and real PSIPRED weights, five sequences of 20 to 250 residues). The PSIPRED directory is `psipredDirectory` or `SEQERON_PSIPRED_DATA`. The example uses the synthetic PSIPRED networks of the test suite.

## Core Documentation Reference

- Source: [DisorderPredictor.DisoMine.cs#L262](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.DisoMine.cs#L262)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence of at least 20 letters A-Z (case-insensitive). |
| `psipredDirectory` | string or null | No | Server-side PSIPRED data directory; default: environment variable SEQERON_PSIPRED_DATA. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Per-residue disorder probability in [0,1] |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | DisoMine needs at least 20 residues |
| 1001 | PSIPRED weight files are third-party licensed and not bundled: give psipredDirectory or set SEQERON_PSIPRED_DATA |
| 1001 | PSIPRED weight files not usable under the directory |

## Examples

### Example 1: Twenty residues (synthetic PSIPRED networks of the test suite)

**Request:**
```json
{"sequence": "MKTAYIAKQRQISFVKSHFS", "psipredDirectory": "/opt/psipred/data"}
```

**Response:**
```json
{"scores": [0.8800239998079251, 0.9351199888792033, 0.9436374321149478, 0.9444086437863091, 0.9503415316244875, 0.9503429721567588, 0.9484667097056335, 0.9487020660635922, 0.9505399779729595, 0.9490398495564374, 0.9545589883889751, 0.9607734259194218, 0.9658366271717274, 0.9741251911664935, 0.9796831059289809, 0.9819004319951602, 0.9848290149491434, 0.9884268626742018, 0.9889136532587648, 0.98649746034965]}
```

## Performance

- **Time Complexity:** O(n) GRU steps plus the PSIPRED and EFoldMine feature passes

## See Also

- [predict_psipred_single](predict_psipred_single.md)
- [predict_efoldmine](predict_efoldmine.md)
- [predict_dynamine](predict_dynamine.md)
