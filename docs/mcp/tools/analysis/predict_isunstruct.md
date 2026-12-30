# predict_isunstruct

IsUnstruct (Ising model) disorder predictor.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_isunstruct` |
| **Method ID** | `DisorderPredictor.PredictIsUnstruct` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

IsUnstruct 2.02 (Lobanov & Galzitskaya 2011): probability that each residue is unstructured from an exact one-dimensional Ising-chain partition function (residue-specific energies, state-change coupling, terminus terms, 171 expression-tag / linker patterns). 'unstructured' is probability > 0.5 as the program's 'U'. patterns: all (default), hisTagOnly, none (program option -use_pattern 2 / 1 / 0).

The probabilities equal the unmodified `pred_del.cpp` of the IsUnstruct 2.02 archive (http://bioinfo.protres.ru/IsUnstruct/IsUnstruct_2.02.tar.gz) compiled from source, to 1e-12 on 11 sequences x 3 pattern options (`isunstruct_oracle.tsv`). The parameter set is the program default (`opt_type = 1`); the other four rows are 'for authors only' in the program and are not exposed.

## Core Documentation Reference

- Source: [DisorderPredictor.IsUnstruct.cs#L91](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.IsUnstruct.cs#L91)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence (whitespace skipped, upper-cased; characters other than the 20 amino acids count as the unknown residue). |
| `patterns` | string | No | Pattern option: all (default), hisTagOnly or none. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `probabilities` | number[] | Probability of each residue to be unstructured |
| `inPattern` | boolean[] | Residue lies in a tag-pattern region ('P') |
| `unstructured` | boolean[] | Probability above 0.5 ('U') |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | Unknown patterns: use all, hisTagOnly or none |

## Examples

### Example 1: Ten residues, all patterns

**Request:**
```json
{"sequence": "MKVLAAGIVG"}
```

**Response:**
```json
{"probabilities": [0.983473918695826, 0.9501374848818652, 0.9031486169656807, 0.8843604195358629, 0.8824075487353203, 0.8824659906152575, 0.8845360139912194, 0.885705859207509, 0.912203776945029, 0.9735936985809831], "inPattern": [false, false, false, false, false, false, false, false, false, false], "unstructured": [true, true, true, true, true, true, true, true, true, true]}
```

## Performance

- **Time Complexity:** O(n x patterns) for the pattern search, O(n) for the two recursions

## See Also

- [predict_foldindex](predict_foldindex.md)
- [predict_disorder](predict_disorder.md)
- [predict_espritz](predict_espritz.md)
