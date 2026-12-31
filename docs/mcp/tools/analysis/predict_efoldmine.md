# predict_efoldmine

EFoldMine early-folding residues.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_efoldmine` |
| **Method ID** | `DisorderPredictor.PredictEFoldMine` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EFoldMine (Raimondi et al. 2017) per-residue early-folding probability from the sequence alone: DynaMine backbone, helix, sheet, coil and side-chain predictions, windowed over +-2 residues, through the RBF support-vector classifier of the b2bTools 3.0.9 wheel (Platt probabilities by the LIBSVM pairwise coupling); calls at the reference threshold 0.169. Needs at least 7 residues. The tables are bundled (GPL-3, see Resources/DisoMine/NOTICE.md).

The probability is class 1 of LIBSVM `multiclass_probability` (the sklearn `predict_proba` of the reference), not the plain Platt sigmoid (which differs by about 2e-4). The window values are rounded to three decimals exactly as the wheel does (numpy `rint` for numpy values, Python `round` for Python floats; the two differ on a fourth decimal of exactly 5). The scores equal the unmodified b2bTools code to 1e-9 on six sequences of 7 to 300 residues (`disomine_oracle.tsv`).

## Core Documentation Reference

- Source: [DisorderPredictor.DisoMine.cs#L103](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.DisoMine.cs#L103)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence of at least 7 residues (case-insensitive; letters other than the 20 amino acids read as X in DynaMine). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Per-residue early-folding probability in [0,1] |
| `threshold` | number | Reference threshold (0.169) |
| `earlyFolding` | boolean[] | Per-residue call (score at or above the threshold) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | EFoldMine needs at least 7 residues |

## Examples

### Example 1: Twenty-two residues

**Request:**
```json
{"sequence": "MKTAYIAKQRQISFVKSHFSRQ"}
```

**Response:**
```json
{"scores": [0.017257756261471538, 0.04393276997337292, 0.21374181840613024, 0.2799008742393884, 0.354311121898513, 0.45643083681381724, 0.5, 0.41254559483654835, 0.35085254382047293, 0.2638047675910895, 0.2466049229816872, 0.28212655931872727, 0.260903922374223, 0.29392599055714935, 0.24976195132216378, 0.11763556475985261, 0.0869038220800711, 0.07809166980779642, 0.09287916727666595, 0.08502769703766352, 0.042532095663415925, 0.04359129554559544], "threshold": 0.169, "earlyFolding": [false, false, true, true, true, true, true, true, true, true, true, true, true, true, true, false, false, false, false, false, false, false]}
```

## Performance

- **Time Complexity:** O(n x support vectors) - 2186 support vectors of 25 features per residue

## See Also

- [predict_dynamine](predict_dynamine.md)
- [predict_disomine](predict_disomine.md)
