# bali_score

SP and TC of BAliBASE bali_score 3.01

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bali_score` |
| **Method ID** | `BaliScore.Score` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The BAliBASE scoring program bali_score 3.01 (Thompson, Plewniak & Poch 1999): SP and TC of a test alignment in GCG MSF form against a reference in BAliBASE XML or GCG MSF form, with the program's standard output and error messages. With the core blocks of an XML reference (column score 'coreblock') only those columns count, else the columns with fewer than 20 % gaps (at least one). Sequences are paired by name without case. TC is truncated to whole percents as in the program. VERIFICATION: written after the program's behaviour, checked on hand-computed cases; the byte comparison with the program is pending (hand-off R15-16-msa-scorers).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/BaliScore.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/BaliScore.cs)
- Algorithm doc: [Multiple_Sequence_Alignment.md](../../../algorithms/Alignment/Multiple_Sequence_Alignment.md) (section Alignment accuracy)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Text of the reference alignment (BAliBASE XML or MSF). |
| `test` | string | Yes | Text of the alignment to score (MSF). |
| `referenceName` | string | No | The reference file name the output names. (default: ref_aln) |
| `testName` | string | No | The test file name the output names. (default: test_aln) |
| `verbose` | boolean | No | The program's -v listing of the test alignment with the column results. (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sumOfPairs` | number or null | SP score. |
| `totalColumn` | number | TC score (whole percents). |
| `coreBlocks` | boolean | Core blocks of the XML reference used. |
| `stdout` | string | The program's standard output. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Error: no sequences in <file> |
| 1002 | Error: N sequences in <reference> and M in <test> |
| 1003 | Error: sequence <name> not found in test aln <file> |
| 1004 | Error in reference alignment |

## Examples

### Example 1: MSF reference and test alignment

**Tool Call:**
```json
{
  "tool": "bali_score",
  "arguments": {
    "reference": "PileUp\n\n MSF: 4  Type: P  Check: 0 ..\n\n Name: a  Len: 4  Check: 0  Weight: 1.00\n Name: b  Len: 4  Check: 0  Weight: 1.00\n\n//\n\na  ACGT\nb  ACGT\n\n",
    "test": "PileUp\n\n MSF: 5  Type: P  Check: 0 ..\n\n Name: a  Len: 5  Check: 0  Weight: 1.00\n Name: b  Len: 5  Check: 0  Weight: 1.00\n\n//\n\na  ACG.T\nb  AC.GT\n\n"
  }
}
```

**Response:**
```json
{
  "sumOfPairs": 0.75,
  "totalColumn": 0.75,
  "coreBlocks": false,
  "stdout": "Using GCG format reference alignment\n\nComparing test alignment in test_aln\nwith reference alignment in ref_aln\n\n\tSP score= 0.750\n\n\tTC score= 0.750\nauto test_aln 0.750 0.750\n"
}
```

## See Also

- [bali_column_score](bali_column_score.md)
- [msa_accuracy](msa_accuracy.md)
