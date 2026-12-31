# predict_psipred_single

PSIPRED 4.1 single sequence.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_psipred_single` |
| **Method ID** | `DisorderPredictor.PredictPsipred` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

PSIPRED 4.1 secondary structure (Jones 1999) of one sequence as runpsipred_single runs it: the seq2mtx pseudo-profile (BLOSUM62 x 100), the three first-pass networks averaged by confidence, then psipass2; returns the states C / H / E and the three probabilities (three decimals) per residue. 5 to 9999 letters. Needs the caller's copy of the PSIPRED data/ directory (weights.dat, weights.dat2, weights.dat3, weights_p2.dat; GPL-3, 18 MB, not bundled).

The arithmetic is the C programs' (single precision, `expf`, the first-pass result printed with `%6.3f` and read back by the second network); the result equals `seq2mtx`, `psipred` and `psipass2` compiled from the PSIPRED 4.1 source (github.com/psipred/psipred) on 12 synthetic-weight and 8 real-weight rows (`psipred_oracle.tsv`; exact equality). The PSIPRED directory is read on the server from `psipredDirectory` or the `SEQERON_PSIPRED_DATA` environment variable. The example uses the synthetic networks of the test suite, not the trained weights.

## Core Documentation Reference

- Source: [DisorderPredictor.Psipred.cs#L198](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Psipred.cs#L198)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence of 5 to 9999 letters (case-insensitive). |
| `psipredDirectory` | string or null | No | Server-side PSIPRED data directory; default: environment variable SEQERON_PSIPRED_DATA. |
| `iterations` | integer | No (default 1) | psipass2 iteration count (default 1, as runpsipred_single). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string | The upper-case sequence that was predicted |
| `states` | string | One of C (coil), H (helix), E (strand) per residue |
| `coil` | number[] | Probability of coil |
| `helix` | number[] | Probability of helix |
| `strand` | number[] | Probability of strand |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | PSIPRED (seq2mtx) needs at least 5 residues |
| 1001 | PSIPRED weight files are third-party licensed and not bundled: give psipredDirectory or set SEQERON_PSIPRED_DATA |
| 1001 | PSIPRED weight files not usable under the directory |

## Examples

### Example 1: Fourteen residues (synthetic PSIPRED networks of the test suite)

**Request:**
```json
{"sequence": "MKTAYIAKQRQISF", "psipredDirectory": "/opt/psipred/data", "iterations": 1}
```

**Response:**
```json
{"sequence": "MKTAYIAKQRQISF", "states": "EEEEEEEEEECCEE", "coil": [0.271, 0.347, 0.384, 0.19, 0.247, 0.392, 0.403, 0.509, 0.585, 0.425, 0.685, 0.618, 0.687, 0.575], "helix": [0.383, 0.411, 0.492, 0.229, 0.288, 0.343, 0.448, 0.41, 0.505, 0.168, 0.351, 0.342, 0.279, 0.302], "strand": [0.432, 0.458, 0.369, 0.46, 0.489, 0.428, 0.396, 0.641, 0.693, 0.813, 0.571, 0.604, 0.75, 0.678]}
```

## Performance

- **Time Complexity:** O(n x 1.5 million weights) - three first-pass networks of 1215 convolution units (fan-in 369) and 40 hidden units, then the 25-unit second pass

## See Also

- [predict_disomine](predict_disomine.md)
- [predict_efoldmine](predict_efoldmine.md)
