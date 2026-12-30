# predict_foldindex

FoldIndex (Uversky charge-hydropathy) unfolded-region predictor.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_foldindex` |
| **Method ID** | `DisorderPredictor.PredictFoldIndex` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

FoldIndex (Uversky, Gillespie & Fink 2000; Prilusky et al. 2005) per-residue charge-hydropathy score of the window centred on each residue: 2.785 x <H> - |<R>| - 1.151 with <H> the mean Kyte-Doolittle hydropathy rescaled to 0-1 and <R> the mean net charge at pH 7 (K, R +1; D, E -1); negative = natively unfolded. Default window 51 as the server and Sherlocc; null where the window does not fit. sherloccRounding reproduces sherlocc.pl exactly (three-decimal tables and means).

The score equals the FoldIndex block of Sherlocc 1.0 `sherlocc.pl` (lines 687-744, commit b3b4d15) run with perl on 9 sequences x windows 51 / 21 / 20 / 5 / 1 (`foldindex_sherlocc_oracle.tsv`) when `sherloccRounding` is true; without it the unrounded formula differs from Sherlocc by less than 0.0035. An even window has one more residue on the left of the centre (Sherlocc). `unfolded` lists the runs of negative values (0-based, half-open window centres).

## Core Documentation Reference

- Source: [DisorderPredictor.FoldIndex.cs#L42](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.FoldIndex.cs#L42)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence of the 20 standard amino acids (case-insensitive). |
| `window` | integer | No | Window size (default 51); an even window has one more residue on the left of the centre, as Sherlocc. |
| `sherloccRounding` | boolean | No | Reproduce sherlocc.pl: hydropathy table, window means and value rounded to three decimals (default false: unrounded formula). |
| `minimumUnfoldedLength` | integer | No | Shortest reported unfolded region in residues (default 1; Sherlocc's conservative intervals are longer than 25, i.e. 26). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `window` | integer | Window used |
| `scores` | array | FoldIndex of the window centred on each residue (null where the window does not fit) |
| `unfolded` | array | Runs of negative scores (0-based, half-open) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Invalid amino acid detected |
| 1001 | window / minimumUnfoldedLength must be at least 1 |

## Examples

### Example 1: Window 5, rounded as sherlocc.pl

**Request:**
```json
{"sequence": "MKVLDEKRAAGGPSWQ", "window": 5, "sherloccRounding": true}
```

**Response:**
```json
{"window": 5, "scores": [null, null, 0.397, -0.137, -0.137, -0.477, -0.6, -0.471, -0.479, -0.064, 0.317, 0.155, -0.012, -0.204, null, null], "unfolded": [{"start": 3, "end": 10}, {"start": 12, "end": 14}]}
```

## Performance

- **Time Complexity:** O(n x window)

## See Also

- [predict_isunstruct](predict_isunstruct.md)
- [predict_disorder](predict_disorder.md)
- [predict_espritz](predict_espritz.md)
