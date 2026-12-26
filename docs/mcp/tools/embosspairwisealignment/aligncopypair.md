# aligncopypair

EMBOSS 6.6.0 aligncopypair: reads an alignment of two sequences and writes it as a pairwise alignment.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `aligncopypair` |
| **Method ID** | `Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.Aligncopypair` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 aligncopypair: like aligncopy for an alignment of exactly two sequences, written as a PAIRWISE alignment in the format alignFormat (default simple; the range of each sequence is cut out of its row, the length of the alignment is that of the shorter of the two sequences before the cut). A set of other than two sequences is refused with the message of the program. Returns the text of out.txt. VERIFICATION: standard output, error stream, exit status and written files equal to the installed aligncopypair 6.6.0 on 290 of 300 recorded runs (the other 10 end in a signal of the program: refused), every input format of seqret, ranges, all alignment formats. B09 WP109, F409.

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

### Example 1: An alignment of two nucleotide sequences as a pair

**Tool Call:**
```json
{
  "tool": "aligncopypair",
  "arguments": {
    "sequences": ">x\nACGT-ACGTAGG\n>y\nACGTTACGTAGG\n",
    "alignFormat": "pair"
  }
}
```

**Response:**
```json
{
  "text": "########################################\n# Program: aligncopypair\n# Rundate: X\n# Commandline: aligncopypair\n#    -auto\n#    -sequences sequences.dat\n#    -aformat pair\n#    -outfile out.txt\n# Align_format: pair\n# Report_file: out.txt\n########################################\n\n#=======================================\n#\n# Aligned_sequences: 2\n# 1: x\n# 2: y\n# Matrix: EDNAFULL\n#\n# Length: 12\n# Identity:      11/12 (91.7%)\n# Similarity:    11/12 (91.7%)\n# Gaps:           1/12 ( 8.3%)\n# \n#\n#=======================================\n\nx                  1 ACGT-ACGTAGG     11\n                     |||| |||||||\ny                  1 ACGTTACGTAGG     12\n\n\n#---------------------------------------\n#---------------------------------------\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
