# probcons_project

pairwise alignments of a multiple alignment (pc-project)

## Overview

| Property | Value |
|----------|-------|
| **Server** | MultipleAlignment |
| **Tool Name** | `probcons_project` |
| **Method ID** | `ProbConsProgram.RunProject` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ProbCons 1.12's project program (probcons-extra pc-project): ALIGNMENT [-nocompressgaps]. Returns every pair of the multiple alignment as a FASTA file 'name1-name2.fasta' (60 residues per line), without the columns in which both sequences have a gap (kept with -nocompressgaps). A name that would not be a file name gives no file, as in the program. VERIFICATION: equal to the installed pc-project on the committed command lines (scripts/alignment/generate_msa_accuracy_oracle.py).

## Core Documentation Reference

- Source: [Seqeron.Genomics.TCoffee/ProbConsProgram.Extras.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.TCoffee/ProbConsProgram.Extras.cs)
- Algorithm doc: [Multiple_Sequence_Alignment.md](../../../algorithms/Alignment/Multiple_Sequence_Alignment.md) (section Alignment accuracy)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `arguments` | array<string> | Yes | The command-line arguments, one per element, e.g. ["aln.fa"]. |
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

### Example 1: Every pair as a FASTA file

**Tool Call:**
```json
{
  "tool": "probcons_project",
  "arguments": {
    "arguments": [
      "test.fa"
    ],
    "files": {
      "test.fa": ">a\nACDEFG-\n>b\nACD-EFG\n"
    }
  }
}
```

**Response:**
```json
{
  "exitCode": 0,
  "stdout": "",
  "stderr": "",
  "files": {
    "a-b.fasta": ">a\nACDEFG-\n>b\nACD-EFG\n"
  }
}
```

## See Also

- [probcons_compare](probcons_compare.md)
- [probcons_command](probcons_command.md)
