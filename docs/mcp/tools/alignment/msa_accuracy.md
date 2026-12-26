# msa_accuracy

accuracy of a multiple alignment against a reference alignment

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `msa_accuracy` |
| **Method ID** | `MsaAccuracy.Compare` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Compares a test multiple alignment with a reference alignment of the same sequences: sum-of-pairs score (= Q score of Edgar 2004 = FastSP SP-Score), modeler score, SPFN and SPFP (Mirarab & Warnow 2011), the total-column score in two definitions (totalColumn: all residues of a reference column are in one test column - BAliBASE, qscore, MUSCLE; exactTotalColumn: the test column holds exactly these residues - FastSP) and the FastSP compression factors, with the underlying counts of residue pairs and columns. Rows are equal-length strings; gap characters - . ~ ?; rows are paired by name when both name lists are given, else by position; residues compare without case. Lower-case letters can be treated as unaligned in the reference (qscore / MUSCLE convention, FastSP -mlr) or in the test alignment (FastSP -ml). A score whose denominator is zero is null. VERIFICATION: hand-computed cases; Q and TC equal MUSCLE 5.1 -qscore on 600 committed cases.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/MsaAccuracy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/MsaAccuracy.cs)
- Algorithm doc: [Multiple_Sequence_Alignment.md](../../../algorithms/Alignment/Multiple_Sequence_Alignment.md) (section Alignment accuracy)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `referenceRows` | array<string> | Yes | Rows of the reference alignment (equal length). |
| `testRows` | array<string> | Yes | Rows of the alignment to evaluate (equal length; the same sequences). |
| `referenceNames` | array<string> | No | Names of the reference rows (unique); give both name lists or neither. |
| `testNames` | array<string> | No | Names of the test rows (unique). |
| `referenceLowercaseUnaligned` | boolean | No | Lower-case letters of the reference are aligned to nothing. (default: false) |
| `testLowercaseUnaligned` | boolean | No | Lower-case letters of the test alignment are aligned to nothing. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequenceCount` | integer | Sequences. |
| `referenceLength` | integer | Reference columns. |
| `testLength` | integer | Test columns. |
| `sharedHomologies` | integer | Residue pairs aligned in both. |
| `referenceHomologies` | integer | Residue pairs of the reference. |
| `testHomologies` | integer | Residue pairs of the test alignment. |
| `referenceAlignedColumns` | integer | Reference columns with two or more residues. |
| `testAlignedColumns` | integer | Test columns with two or more residues. |
| `referenceSingletonColumns` | integer | Reference columns with one residue. |
| `testSingletonColumns` | integer | Test columns with one residue. |
| `referenceUnalignedResidues` | integer | Lower-case reference residues treated as unaligned. |
| `testUnalignedResidues` | integer | Lower-case test residues treated as unaligned. |
| `correctColumns` | integer | Reference columns whose residues share a test column. |
| `exactlyCorrectColumns` | integer | Reference columns present as identical test columns. |
| `sumOfPairs` | number or null | SP = Q score. |
| `modeler` | number or null | Modeler score. |
| `spfn` | number or null | 1 - SP. |
| `spfp` | number or null | 1 - modeler. |
| `totalColumn` | number or null | TC of BAliBASE / qscore / MUSCLE. |
| `exactTotalColumn` | number or null | TC of FastSP. |
| `compressionNaive` | number or null | Test columns / reference columns. |
| `compression` | number or null | FastSP compression factor. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A row is null, rows of unequal length, different sequences or residues in the two alignments, or names given for one side only |

## Examples

### Example 1: Two of the ten reference pairs are lost

**Tool Call:**
```json
{
  "tool": "msa_accuracy",
  "arguments": {
    "referenceRows": [
      "AC-GT",
      "ACAGT",
      "A--GT"
    ],
    "testRows": [
      "ACG-T",
      "ACAGT",
      "A-G-T"
    ]
  }
}
```

**Response:**
```json
{
  "sequenceCount": 3,
  "referenceLength": 5,
  "testLength": 5,
  "sharedHomologies": 8,
  "referenceHomologies": 10,
  "testHomologies": 10,
  "referenceAlignedColumns": 4,
  "testAlignedColumns": 4,
  "referenceSingletonColumns": 1,
  "testSingletonColumns": 1,
  "referenceUnalignedResidues": 0,
  "testUnalignedResidues": 0,
  "correctColumns": 3,
  "exactlyCorrectColumns": 3,
  "sumOfPairs": 0.8,
  "modeler": 0.8,
  "spfn": 0.19999999999999996,
  "spfp": 0.19999999999999996,
  "totalColumn": 0.75,
  "exactTotalColumn": 0.75,
  "compressionNaive": 1,
  "compression": 1
}
```

## See Also

- [bali_score](bali_score.md)
- [bali_column_score](bali_column_score.md)
