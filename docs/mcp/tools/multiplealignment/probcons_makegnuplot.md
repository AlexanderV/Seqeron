# probcons_makegnuplot

gnuplot script of column reliability scores (pc-makegnuplot)

## Overview

| Property | Value |
|----------|-------|
| **Server** | MultipleAlignment |
| **Tool Name** | `probcons_makegnuplot` |
| **Method ID** | `ProbConsProgram.RunMakeGnuPlot` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ProbCons 1.12's makegnuplot program (probcons-extra pc-makegnuplot): ANNOTSCORES [REFSCORES]. Writes the gnuplot script 'temporary_gnuplot_script' that plots the column reliability scores of probcons -annot (or pc-compare -annot), with the reference scores as boxes when a second file is given. The program then runs gnuplot to draw reliability.ps; no external program is run here. VERIFICATION: script equal to the installed pc-makegnuplot on the committed command lines (scripts/alignment/generate_msa_accuracy_oracle.py).

## Core Documentation Reference

- Source: [Seqeron.Genomics.TCoffee/ProbConsProgram.Extras.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.TCoffee/ProbConsProgram.Extras.cs)
- Algorithm doc: [Multiple_Sequence_Alignment.md](../../../algorithms/Alignment/Multiple_Sequence_Alignment.md) (section Alignment accuracy)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `arguments` | array<string> | Yes | The command-line arguments: the score file and optionally the reference score file. |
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

### Example 1: Script for one score file

**Tool Call:**
```json
{
  "tool": "probcons_makegnuplot",
  "arguments": {
    "arguments": [
      "scores"
    ],
    "files": {
      "scores": "100\n50\n0\n"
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
    "temporary_gnuplot_script": "set title \"Column Reliability Scores\"\nset xlabel \"Alignment Position\"\nset ylabel \"Column Reliability\"\nset xr [1:3]\nset term postscript enhanced color\nset output \"reliability.ps\"\nplot \"scores\" title \"predicted\" with histeps lt 1 lw 3\n"
  }
}
```

## See Also

- [probcons_compare](probcons_compare.md)
- [probcons_command](probcons_command.md)
