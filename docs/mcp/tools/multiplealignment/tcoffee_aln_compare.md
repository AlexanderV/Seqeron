# tcoffee_aln_compare

compare alignments as t_coffee -other_pg aln_compare

## Overview

| Property | Value |
|----------|-------|
| **Server** | MultipleAlignment |
| **Tool Name** | `tcoffee_aln_compare` |
| **Method ID** | `TCoffeeAligner.TCoffeeAlnCompare` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

t_coffee -other_pg aln_compare of T-Coffee 13.41 as a function of its command line and the text of the files it names: compares a test alignment (-al2) with a reference (-al1; FASTA, Clustal, MSF, PIR or PHYLIP) by residue pairs (-compare_mode sp, default), columns (column) or whole columns (tc); categories of pairs from structure strings (-st, -io_cat, -sim_cat, -sep), similarity (-sim_aln, -sim_matrix), the output format (-io_format h/H/t/s/p, -f), the reference re-printed with the reproduced pairs in upper case (-output_aln, -output_aln_threshold, -output_aln_modif, -output_aln_format clustalw / aln / fasta / msf / pir / phylip, -output_aln_file), -print_pair, comparison with a T-Coffee library (-lib) and of the sequences only (-pep, -count). Returns the program's exit status, standard output, standard error and written files, plus the parsed numbers (total, per sequence, per pair) of an alignment comparison. Where the program crashes or reads uninitialized memory the exit status is 1 with a message. VERIFICATION: exit status, standard output, -print_pair lines and written files equal the installed t_coffee 13.41 on 800 committed command lines (CPU time and temporary file names aside; scripts/alignment/generate_msa_accuracy_oracle.py).

## Core Documentation Reference

- Source: [Seqeron.Genomics.TCoffee/TCoffeeAligner.AlnCompare.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.TCoffee/TCoffeeAligner.AlnCompare.cs)
- Algorithm doc: [Multiple_Sequence_Alignment.md](../../../algorithms/Alignment/Multiple_Sequence_Alignment.md) (section Alignment accuracy)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `arguments` | array<string> | Yes | The arguments after 'aln_compare', one per element, e.g. ["-al1", "ref.aln", "-al2", "test.aln", "-compare_mode", "column"]. |
| `files` | object | No | The text of the files the arguments name: file name -> text. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `exitCode` | integer | The program's exit status (1 = error). |
| `stdout` | string | Standard output. |
| `stderr` | string | Standard error. |
| `files` | object<string,string> | Written files: name -> text. |
| `scores` | object or null | Parsed numbers of an alignment comparison: sequences, categories, total, perSequence, perPair (similarity, percent, categoryShare, pairs). |

## Errors

| Code | Message |
|------|---------|
| 1001 | arguments is null |

## Examples

### Example 1: Sum-of-pairs comparison of a test alignment with a reference

**Tool Call:**
```json
{
  "tool": "tcoffee_aln_compare",
  "arguments": {
    "arguments": [
      "-al1",
      "ref.fa",
      "-al2",
      "test.fa"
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
  "stdout": "*****************************************************\nseq1       seq2          Sim   [ALL]           Tot  \nref           2         100.0    50.0 [100.0]   [   12]\n",
  "stderr": "",
  "files": {},
  "scores": {
    "sequences": [
      "a",
      "b"
    ],
    "categories": [
      "[ALL]"
    ],
    "total": {
      "similarity": 100,
      "percent": [
        50
      ],
      "categoryShare": [
        100
      ],
      "pairs": 12
    },
    "perSequence": [
      {
        "similarity": 100,
        "percent": [
          50
        ],
        "categoryShare": [
          100
        ],
        "pairs": 12
      },
      {
        "similarity": 100,
        "percent": [
          50
        ],
        "categoryShare": [
          100
        ],
        "pairs": 12
      }
    ],
    "perPair": [
      {
        "similarity": 100,
        "percent": [
          50
        ],
        "categoryShare": [
          100
        ],
        "pairs": 12
      }
    ]
  }
}
```

## See Also

- [probcons_compare](probcons_compare.md)
- [msa_accuracy](../alignment/msa_accuracy.md)
