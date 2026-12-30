# predict_ronn

RONN disorder predictor.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_ronn` |
| **Method ID** | `DisorderPredictor.PredictRonn` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

RONN (Yang, Thomson, McNeil & Esnouf 2005): probability that each residue is natively disordered, from ten bio-basis-function networks that compare every 19-residue window with ~330 prototype fragments (BLOSUM62-like similarity) and convert the network output to a posterior with the disorder prior. Numerics and the ten prototype databases are those of BioJava JRONN (single precision). A residue is disordered when its score rounded to two decimals is above 0.5; regions are maximal runs of such residues.

The scores equal BioJava `ORonnModel` / `ORonn.call()` (ModelLoader, RonnConstraint and ORonnModel compiled from source with javac, run exactly as `ORonn.call()`) to 2e-6 (the Java float resolution) on 10 sequences x 3 priors (`ronn_oracle.tsv`). RONN uses its own substitution table (38 cells differ from BLOSUM62, 26 are asymmetric), reproduced as is. The prototype files are the BioJava resources unchanged (see `Resources/Ronn/NOTICE.md`).

## Core Documentation Reference

- Source: [DisorderPredictor.Ronn.cs#L119](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Ronn.cs#L119)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence of at least 20 residues (whitespace skipped, upper-cased; letters A-Y; B, J, O, U and X read as alanine as in the reference; Z and other characters are rejected). |
| `disorderPrior` | number | No | Prior probability of disorder, strictly between 0 and 1 (default 0.53 as JRONN). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scores` | number[] | Probability of disorder of each residue (mean of the ten networks) |
| `disordered` | boolean[] | Score rounded to two decimals above 0.5 |
| `regions` | DisorderSpanItem[] | Maximal disordered runs (0-based, half-open `start`/`end`) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | RONN needs at least 20 residues |
| 1001 | RONN cannot read the character |
| 1001 | The prior of disorder must lie strictly between 0 and 1 |

## Examples

### Example 1: Twenty residues

**Request:**
```json
{"sequence": "MKTAYIAKQRQISFVKSHFS"}
```

**Response:**
```json
{"scores": [0.5630661249160767, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.5097843408584595, 0.4565025866031647], "disordered": [true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, true, false], "regions": [{"start": 0, "end": 19}]}
```

## Performance

- **Time Complexity:** O(n x 10 models x ~330 prototypes x ~100 offsets x 19): about 1-2 s for 300 residues (the ten models run in parallel)

## See Also

- [predict_dynamine](predict_dynamine.md)
- [predict_isunstruct](predict_isunstruct.md)
- [predict_foldindex](predict_foldindex.md)
- [predict_disorder](predict_disorder.md)
