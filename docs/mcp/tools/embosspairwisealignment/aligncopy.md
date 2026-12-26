# aligncopy

EMBOSS 6.6.0 aligncopy: reads an alignment (any input format of seqret) and writes it in an alignment format.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `aligncopy` |
| **Method ID** | `Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.Aligncopy` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 aligncopy: reads a set of aligned sequences (any input format of seqret) and writes it as one alignment in the alignment format alignFormat (every -aformat of EMBOSS, default simple; the program copies the sequences with their ranges: -sbegin / -send cut the residues out of every row and the alignment keeps the names, the optional name and comment are put in the header of the alignment). The sequence set is padded with gaps to the longest sequence. Returns the text of the output file out.txt (and any other file the program wrote). The ported program is refused (ArgumentException) with the message the program prints when it dies; the inputs on which the installed program ends in a signal after reading them (a set that its reader cannot read) are refused too. VERIFICATION: standard output, error stream, exit status and written files equal to the installed aligncopy 6.6.0 on 298 of 300 recorded runs (the other 2 end in a signal of the program: refused), every input format of seqret, ranges, all alignment formats. B09 WP109, F409.

## Core Documentation Reference

- Source: [EmbossPairwisePrograms.AlignCopy.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.AlignCopy.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The text of the alignment (any input format of seqret, e.g. aligned FASTA, Clustal, MSF, Phylip, Stockholm), or sequences as text; the sequences of a set are padded with gaps to the longest one. |
| `name` | string | No | The name of the alignment (-name), put in the header. |
| `comment` | string | No | A comment (-comment), put in the header. |
| `alignFormat` | string | No | The alignment format (-aformat, default simple): simple, pair, fasta, msf, clustal, mega, nexus, phylip, selex, treecon, markx0 ... markx10, match, multiple, score, srs, tcoffee, unknown, sam, ... |
| `alignWidth` | integer | No | The residues per line of the alignment (-awidth). |
| `alignQualifiers` | string | No | Alignment qualifiers as typed on the command line: -aaccshow -adesshow -ausashow -aglobal -aname NAME -aextension EXT -adirectory DIR. |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a matrix file, a file named by a USA, @file). |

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

### Example 1: An alignment of three proteins as FASTA

**Tool Call:**
```json
{
  "tool": "aligncopy",
  "arguments": {
    "sequences": ">a first\nMKV-LAAGIV\n>b second\nMKVALAAGIV\n>c third\nMRV-LSAGIL\n",
    "alignFormat": "fasta"
  }
}
```

**Response:**
```json
{
  "text": ">a first\nMKV-LAAGIV\n>b second\nMKVALAAGIV\n>c third\nMRV-LSAGIL\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
