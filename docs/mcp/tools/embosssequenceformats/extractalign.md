# extractalign

EMBOSS 6.6.0 extractalign: extracts the same regions from every sequence of a multiple alignment.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `extractalign` |
| **Method ID** | `Seqeron.Genomics.Emboss.SequenceFormats.EmbossSequencePrograms.Extractalign` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 extractalign: the same regions (default the whole range of the set, narrowed by -sbegin / -send) are cut out of every sequence of an aligned set and the pieces are joined, so the columns stay aligned; regions are as for extractseq ('4-57,78-94', '1:45 67=99'). Returns the aligned set in outputFormat (gaps are kept in the output formats that have them). VERIFICATION: standard output, error stream, exit status and written files equal to the installed extractalign 6.6.0 on 289 of 300 recorded runs (11 end in a signal of the program: refused), every input format of seqret, ranges, output formats. B09 WP109, F410.

## Core Documentation Reference

- Source: [EmbossSequencePrograms.Extractalign.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.Extractalign.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The text of the alignment (any input format of seqret), or sequences as text; shorter sequences are padded with gaps. |
| `regions` | string | No | The regions (-regions): '4-57,78-94', '1:45 67=99'; default the range of the set. |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
| `outputFormat` | string | No | The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file). |
| `sequenceValue` | string | No | The USA of the sequence input (-sequence) as the program reads it, instead of the text: [format::]file[begin:end:r], file:id, @list, asis::SEQUENCE. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The text of the main output of the program (the alignment / table file out.txt, or the sequence output). |
| `files` | object | The other files the program wrote, by name. |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequences cannot be empty |
| 1002 | The program died: the messages of the library (a value it refuses, an input no reader reads, a set of the wrong size, a protein that is not found), or an input on which the reference program ends in a signal (refused) |

## Examples

### Example 1: Two regions of an alignment

**Tool Call:**
```json
{
  "tool": "extractalign",
  "arguments": {
    "sequences": ">x\nACGT-ACGTAGG\n>y\nACGTTACGTAGG\n>z\nACCT-ACGTAGC\n",
    "regions": "2-5,8-10"
  }
}
```

**Response:**
```json
{
  "text": ">x\nCGT-GTA\n>y\nCGTTGTA\n>z\nCCT-GTA\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
