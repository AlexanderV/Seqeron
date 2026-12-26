# probcons_compare

score an alignment against a reference (pc-compare)

## Overview

| Property | Value |
|----------|-------|
| **Server** | MultipleAlignment |
| **Tool Name** | `probcons_compare` |
| **Method ID** | `ProbConsProgram.RunCompare` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ProbCons 1.12's compare program (probcons-extra pc-compare): TEST REFERENCE [BALIBASE_ANNOT_FILE] [-col] [-core] [-caps] [-annot FILE]. Prints 'name TP TP+FN TP+FP fD fM': the residue pairs (or, with -col, the columns) of the test alignment found in the reference; fD = TP / reference (sum-of-pairs score), fM = TP / test (modeler score). Sequences are matched by their full FASTA header (MSF also read); -core counts only reference pairs of core residues ('h'; upper case with -caps; the BPOS ranges of a BAliBASE annotation file given as a further argument); -annot writes the percentage of correct pairs of every test column. Where the program reads outside its arrays the exit status is 1. VERIFICATION: equal to the installed pc-compare on the committed command lines (500 runs of the three probcons-extra programs; scripts/alignment/generate_msa_accuracy_oracle.py).

## Core Documentation Reference

- Source: [Seqeron.Genomics.TCoffee/ProbConsProgram.Extras.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.TCoffee/ProbConsProgram.Extras.cs)
- Algorithm doc: [Multiple_Sequence_Alignment.md](../../../algorithms/Alignment/Multiple_Sequence_Alignment.md) (section Alignment accuracy)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `arguments` | array<string> | Yes | The command-line arguments, one per element, e.g. ["test.fa", "ref.fa", "-col"]. |
| `files` | object | No | The text of the files the arguments name: file name -> text. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `exitCode` | integer | The program's exit status (1 = error). |
| `stdout` | string | Standard output. |
| `stderr` | string | Standard error. |
| `files` | object<string,string> | Written files: name -> text. |

## Errors

| Code | Message |
|------|---------|
| 1001 | arguments is null |

## Examples

### Example 1: Residue pairs

**Tool Call:**
```json
{
  "tool": "probcons_compare",
  "arguments": {
    "arguments": [
      "test.fa",
      "ref.fa"
    ],
    "files": {
      "ref.fa": ">a\nACDEFG\n>b\nACDEFG\n",
      "test.fa": ">a\nACDEFG-\n>b\nACD-EFG\n"
    }
  }
}
```

**Response:**
```json
{
  "exitCode": 0,
  "stdout": "ref 3 6 5 0.5 0.6\n",
  "stderr": "",
  "files": {}
}
```

### Example 2: Columns

**Tool Call:**
```json
{
  "tool": "probcons_compare",
  "arguments": {
    "arguments": [
      "test.fa",
      "ref.fa",
      "-col"
    ],
    "files": {
      "ref.fa": ">a\nACDEFG\n>b\nACDEFG\n",
      "test.fa": ">a\nACDEFG-\n>b\nACD-EFG\n"
    }
  }
}
```

**Response:**
```json
{
  "exitCode": 0,
  "stdout": "ref 3 6 7 0.5 0.428571\n",
  "stderr": "",
  "files": {}
}
```

## See Also

- [tcoffee_aln_compare](tcoffee_aln_compare.md)
- [probcons_project](probcons_project.md)
- [probcons_makegnuplot](probcons_makegnuplot.md)
