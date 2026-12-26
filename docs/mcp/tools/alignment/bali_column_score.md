# bali_column_score

column score of the core blocks (bali_score 4.0)

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `bali_column_score` |
| **Method ID** | `BaliScore.ColumnScore` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The programs of BAliBASE bali_score 4.0 (rv100): the column score CS of the core blocks, which a BAliBASE XML reference gives as BLOCK features of its sequences; the test alignment is MSF or FASTA. mode 'overall' = bali_score, 'reliable' = bali_score_reliable (sequences with a SEQERR feature take no part), 'blocks' = bali_score_block (one line per core block: block, first sequence, start, end, length, percentage of sequences, conservation from Gonnet PAM250 distances, percentage of predicted disorder, block column score). The result carries the program's standard output. VERIFICATION: written after the programs' behaviour, checked on hand-computed cases; the byte comparison with the programs is pending (hand-off R15-16-msa-scorers).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/BaliScore.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/BaliScore.cs)
- Algorithm doc: [Multiple_Sequence_Alignment.md](../../../algorithms/Alignment/Multiple_Sequence_Alignment.md) (section Alignment accuracy)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Text of the BAliBASE XML reference alignment. |
| `test` | string | Yes | Text of the alignment to score (MSF or FASTA). |
| `mode` | string | No | overall, reliable or blocks. (default: overall) |
| `referenceName` | string | No | The reference file name the output names. (default: ref_aln) |
| `testName` | string | No | The test file name the output names. (default: test_aln) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `columnScore` | number | CS over the scored blocks. |
| `blocks` | array | The scored core blocks (index, firstSequence, startColumn, endColumn, length, percentSequences, meanDistance, percentDisorder, columnScore). |
| `stdout` | string | The program's standard output. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Bad format in reference aln file [<file>] |
| 1002 | Error: no sequences in <file> |
| 1003 | Error: sequence <name> not found in test aln <file> |
| 1004 | Unknown mode |

## Examples

### Example 1: One core block, one of its four columns broken

**Tool Call:**
```json
{
  "tool": "bali_column_score",
  "arguments": {
    "reference": "<?xml version=\"1.0\"?>\n<macsim>\n<alignment>\n<sequence>\n<seq-name>a</seq-name>\n<feature-table>\n<feature>\n<ftype>BLOCK</ftype>\n<fstart>1</fstart>\n<fstop>4</fstop>\n<fcolor>0</fcolor>\n</feature>\n</feature-table>\n<seq-data>ACGT</seq-data>\n</sequence>\n<sequence>\n<seq-name>b</seq-name>\n<feature-table>\n<feature>\n<ftype>BLOCK</ftype>\n<fstart>1</fstart>\n<fstop>4</fstop>\n<fcolor>0</fcolor>\n</feature>\n</feature-table>\n<seq-data>ACGT</seq-data>\n</sequence>\n</alignment>\n</macsim>\n",
    "test": ">a\nACG-T\n>b\nAC-GT\n"
  }
}
```

**Response:**
```json
{
  "columnScore": 0.75,
  "blocks": [
    {
      "index": 0,
      "firstSequence": "a",
      "startColumn": 0,
      "endColumn": 3,
      "length": 4,
      "percentSequences": 100,
      "meanDistance": 1,
      "percentDisorder": 0,
      "columnScore": 0.75
    }
  ],
  "stdout": "\nComparing test alignment in test_aln\nwith reference alignment in ref_aln\n\n\tCS score= 0.750\n"
}
```

## See Also

- [bali_score](bali_score.md)
- [msa_accuracy](msa_accuracy.md)
