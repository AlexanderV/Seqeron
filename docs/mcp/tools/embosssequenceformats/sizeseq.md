# sizeseq

EMBOSS 6.6.0 sizeseq: the sequences of a set sorted by their length without gaps (the Shell sort of the library), shortest first or with descending the longest first.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `sizeseq` |
| **Method ID** | `Seqeron.Genomics.Emboss.SequenceFormats.EmbossSequencePrograms.Sizeseq` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 sizeseq: the sequences of the set are sorted by their length without gaps (the Shell sort of the library, ajSeqsetSortLen: sequences of equal length may change places as they do in the program) and written, the shortest first or, with descending, the longest first; with -feature the features of the sequences are written with them. Equals the installed program on 320 runs (every input format of seqret, ranges, the output formats, the feature output; byte for byte). B09 WP112j, F456.

## Core Documentation Reference

- Source: [EmbossSequencePrograms.SetOutput.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.SetOutput.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The text of the sequence file (any input format of seqret), or a sequence as letters. |
| `descending` | boolean | No | Return the longest sequence first (-descending; by default the shortest is first). (default: false) |
| `sequenceFormat` | string | No | The input format (-sformat1); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes, -ufo1 / -fformat1 / -fopenfile1 (the feature input). |
| `outputFormat` | string | No | The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file). |
| `sequencesValue` | string | No | The USA of the sequence input (-sequences) as the program reads it, instead of the text: [format::]file[begin:end:r], file:id, @list, asis::SEQUENCE. |
| `feature` | boolean | No | Use the features of the sequences (-feature): they are written into the sequence file (a format that has features, no featureUfo) or to a feature file that is returned in files (default name stdout.gff; featureFormat, featureFile, featureDirectory, featureUfo set the format, name, directory and UFO). |
| `featureFormat` | string | No | The format of the feature file (-offormat; default gff): gff3 gff2 gff embl genbank swiss pir tagseq bed dasgff debug ...; an unknown name is written as gff3 with the library's messages. |
| `featureFile` | string | No | The name of the feature file (-ofname; default: the name of the sequence output and the feature format as typed). |
| `featureDirectory` | string | No | The directory of the feature file (-ofdirectory). |
| `featureUfo` | string | No | The UFO of the feature output (-oufo): [format::]file. |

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

### Example 1: Four sequences, shortest first

**Tool Call:**
```json
{
  "tool": "sizeseq",
  "arguments": {
    "sequences": ">long a long one\nACGTACGTACGTACGTACGT\n>short a short one\nACGTAC\n>middle\nACGTACGTACGT\n>gapped\nAC--GT--AC\n"
  }
}
```

**Response:**
```json
{
  "text": ">short a short one\nACGTAC\n>gapped\nAC--GT--AC\n>middle\nACGTACGTACGT\n>long a long one\nACGTACGTACGTACGTACGT\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
