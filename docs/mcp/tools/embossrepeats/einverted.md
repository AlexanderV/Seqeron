# einverted

EMBOSS 6.6.0 einverted: inverted repeats found by a dynamic-programming score along the diagonal of the sequence and its reverse complement.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossRepeats |
| **Tool Name** | `einverted` |
| **Method ID** | `Seqeron.Genomics.Emboss.Repeats.EmbossRepeatProgramRunner.Run("einverted")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 einverted: finds inverted repeats (the two arms of a hairpin, with a gap between them) in a nucleotide sequence by the score of a dynamic-programming matrix along the diagonal of the sequence and its reverse complement (match, mismatch, gap penalty gap, threshold): the hairpins of at least score threshold are listed with the two arms aligned; the sequence of the repeats is the second output (files out.seq). Returns the text of the report file out.txt and the other files the program wrote. The ported program is refused (ArgumentException) with the message the program prints when it dies, and on the inputs on which the installed program ends in a signal (a maxRepeat below 2, a threshold so large that its loop runs past the matrix, a matrix of more than 2^27 cells). VERIFICATION: standard output, error stream, exit status and files equal to the installed einverted 6.6.0 on 335 of 360 recorded runs (the other 25 end in a signal of the program or exceed the matrix limit: refused), every option. B09 WP110c, F426.

## Core Documentation Reference

- Source: [EmbossRepeatCommandPrograms.Einverted.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Repeats/EmbossRepeatCommandPrograms.Einverted.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The nucleotide sequence(s) as text (any input format of seqret, e.g. FASTA). |
| `gap` | integer | No | Gap penalty (-gap, default 12). |
| `threshold` | integer | No | Minimum score threshold (-threshold, default 50). |
| `match` | integer | No | Match score (-match, default 3). |
| `mismatch` | integer | No | Mismatch score (-mismatch, default -4). |
| `maxRepeat` | integer | No | Maximum separation between the start of the repeat and the end of the inverted repeat (-maxrepeat, default 2000). |
| `outputFormat` | string | No | The sequence output format (-osformat) of the repeats: fasta (default), embl, genbank, gcg, ... every format of seqret. |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The text of the main output of the program (the report file out.txt, or the data file of the graph). |
| `files` | object | The other files the program wrote, by name. |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequences cannot be empty |
| 1002 | The program died: the messages of the library (a value it refuses, an input no reader reads), or an input on which the reference program ends in a signal (refused) |

## Examples

### Example 1: Hairpins of at least score 30

**Tool Call:**
```json
{
  "tool": "einverted",
  "arguments": {
    "sequences": ">hp1 hairpin\nGGATCATGCGCTAGCTAGGTTTTCCCCTAGCTAGCGCATACGTTAGC\n>hp2 second\nTTGACCATGATGCGCTAGCTAGGAAAACCTAGCTAGCGCATGGATCCATTGA\n",
    "threshold": 30
  }
}
```

**Response:**
```json
{
  "text": "\nhp1: Score 42: 14/14 (100%) matches, 0 gaps\n       6 atgcgctagctagg 19      \n         ||||||||||||||\n      39 tacgcgatcgatcc 26      \n\nhp2: Score 42: 14/14 (100%) matches, 0 gaps\n      10 atgcgctagctagg 23      \n         ||||||||||||||\n      41 tacgcgatcgatcc 28      \n",
  "files": {
    "out.seq": ">hp1_6_19\natgcgctagctagg\n>hp1_26_39\ncctagctagcgcat\n>hp2_0_0\natgcgctagctagg\n>hp2_0_0\ncctagctagcgcat\n"
  },
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
