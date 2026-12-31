# predict_disopred3

DISOPRED 3.1 (disorder + protein binding).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_disopred3` |
| **Method ID** | `DisorderPredictor.PredictDisopred3` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

DISOPRED 3.1 (Jones & Cozzetto 2015): the DISOPRED2 linear classifiers, the window neural network and the nearest-neighbour library combined by a second network (disorder score and call), and the LIBSVM protein-binding model within the disordered regions. Input is a PSI-BLAST makemat profile (profile) or, when none is given, the single-sequence seq2mtx profile of the sequence (at least 14 residues; a degraded input, the programs were trained on three-iteration profiles). Needs the caller's DISOPRED distribution (data/ directory and dso_lib library; restricted licence, not bundled).

The five programs of the pipeline (`disopred2`, `diso_neu_net`, `diso_neighb`, `combine`, `svm-predict`) and the Perl glue of `run_disopred.pl` are ported with the rounding of every intermediate text file (3 decimals, 2 decimals, integers, `%.6f`, `%g`), and equal the programs compiled from the repository source on 5 profiles with synthetic data and on 2 with the real trained data (`TestData/Disorder/Disopred3`). Reference quirks kept (the first residue is scored on the last header line, the network's composition inputs are zero, the combination reads the unsmoothed DISOPRED2 score, the feature builder takes profile column 21 for tryptophan) are listed in the remarks of `DisorderPredictor.PredictDisopred3`. The real nearest-neighbour library (`dso_lib.tar.gz`) was not downloadable (HTTP 503 on 2026-12-30), so no real-library oracle exists; the example uses the synthetic data of the test suite.

## Core Documentation Reference

- Source: [DisorderPredictor.Disopred3Programs.cs#L236](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Disopred3Programs.cs#L236)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string or null | No | Protein sequence (at least 14 letters); ignored when profile is given. |
| `profile` | string or null | No | Optional PSI-BLAST profile text (makemat -P layout: length, sequence, 12 header lines, one 26-column row per residue). |
| `dataDirectory` | string or null | No | Server-side DISOPRED data/ directory; default: environment variable SEQERON_DISOPRED_DATA. |
| `libraryDirectory` | string or null | No | Server-side dso_lib directory; default: environment variable SEQERON_DISOPRED_LIB. |
| `falsePositiveRate` | integer | No (default 5) | False-positive rate 1-10 (%) of the DISOPRED2 call (default 5); the combined score does not depend on it. |
| `proteinBinding` | boolean | No (default true) | Run the protein-binding step (default true). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string | The query sequence |
| `disopred2Score` | number[] | DISOPRED2 raw score (three decimals) |
| `disopred2SmoothedScore` | number[] | DISOPRED2 score after the 15-wide filter |
| `disopred2Disordered` | boolean[] | DISOPRED2 call at the false-positive rate |
| `neuralNetworkScore` | number[] | Window network output difference, negative where ordered |
| `nearestNeighbourScore` | integer[] | Nearest-neighbour similarity, negative where ordered |
| `disorderScore` | number[] | Combined DISOPRED3 disorder score (two decimals) |
| `disordered` | boolean[] | Combined call (score not below 0.5) |
| `proteinBindingScore` | (number or null)[] | Protein-binding probability of the disordered residues, otherwise null |
| `proteinBindingStates` | string | ^ protein binding, - disordered, . ordered per residue; empty when proteinBinding is false |

## Errors

| Code | Message |
|------|---------|
| 1001 | Give a sequence or a PSI-BLAST profile |
| 1001 | falsePositiveRate must be 1 to 10 |
| 1001 | DISOPRED needs at least 14 residues |
| 1001 | The DISOPRED nearest-neighbour library (dso_lib) is third-party licensed and not bundled: give libraryDirectory or set SEQERON_DISOPRED_LIB |
| 1001 | DISOPRED data files are third-party licensed and not bundled: give dataDirectory or set SEQERON_DISOPRED_DATA |
| 1001 | DISOPRED data files not usable under the directory |

## Examples

### Example 1: Fourteen residues (synthetic DISOPRED data of the test suite)

**Request:**
```json
{"sequence": "MKTAYIAKQRQISF", "dataDirectory": "/opt/disopred/data", "libraryDirectory": "/opt/disopred/dso_lib", "falsePositiveRate": 5, "proteinBinding": true}
```

**Response:**
```json
{"sequence": "MKTAYIAKQRQISF", "disopred2Score": [0.023, 0.14, 0.185, 0.264, 0.018, 0.443, 0.18, 0.972, 0.988, 0.996, 1, 0.985, 1, 0.99], "disopred2SmoothedScore": [0.023, 0.14, 0.185, 0.264, 0.018, 0.443, 0.18, 0.972, 0.988, 0.996, 1, 0.985, 1, 0.99], "disopred2Disordered": [false, false, false, false, false, false, false, true, true, true, true, true, true, true], "neuralNetworkScore": [0.06, 0.12, 0.1, 0.03, -0.04, 0, 0.03, 0, 0.09, -0.01, 0.02, 0.15, 0.12, 0.02], "nearestNeighbourScore": [999999, 999999, 999999, 999999, 999999, 999999, 999999, 999999, 999999, 999999, 999999, 999999, 999999, 999999], "disorderScore": [0.85, 0.92, 0.87, 0.75, 0.69, 0.75, 0.77, 0.84, 0.86, 0.62, 0.57, 0.57, 0.52, 0.68], "disordered": [true, true, true, true, true, true, true, true, true, true, true, true, true, true], "proteinBindingScore": [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.49, 0.49, 0.49, 0.5, 0.5, 0.5, 0.5, 0.5], "proteinBindingStates": "^^^^^^---^^^^^"}
```

## Performance

- **Time Complexity:** O(n x library residues x 7) for the nearest-neighbour search, O(n x support vectors) for the protein-binding step

## See Also

- [predict_iupred3](predict_iupred3.md)
- [predict_espritz](predict_espritz.md)
- [predict_disomine](predict_disomine.md)
