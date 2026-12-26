# consambig_program

EMBOSS 6.6.0 consambig as the program runs it: the ambiguity-code consensus of an alignment file.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossMotifs |
| **Tool Name** | `consambig_program` |
| **Method ID** | `Seqeron.Genomics.Emboss.Motifs.EmbossMotifPrograms.Consambig` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 consambig as the PROGRAM runs it: reads an alignment in any input format of seqret (so -sbegin / -send, -snucleotide / -sprotein, names and the sequence output format are those of the program) and writes the ambiguity-code consensus (per column the residue codes OR-ed: nucleotides R = A|G ... N = any, amino acids B = D|N, Z = E|Q, J = I|L, X = all; a column of gaps only gives a gap) as one sequence named name (default the name of the input) in outputFormat. Fewer than two sequences end with the program's 'Insufficient sequences (N) to create a matrix'. The tool consambig is the same computation on bare sequences. VERIFICATION: standard output, error stream, exit status and written files equal to the installed consambig 6.6.0 on 298 of 300 recorded runs (2 end in a signal of the program: refused), every input format of seqret, ranges, output formats. B09 WP109, F413.

## Core Documentation Reference

- Source: [EmbossMotifPrograms.AmbiguousConsensus.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.AmbiguousConsensus.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The text of the alignment (any input format of seqret), or sequences as text; at least two sequences. |
| `name` | string | No | The name of the consensus sequence (-name). |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
| `outputFormat` | string | No | The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file). |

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

### Example 1: Ambiguity consensus of three aligned nucleotide sequences

**Tool Call:**
```json
{
  "tool": "consambig_program",
  "arguments": {
    "sequences": ">x\nACGT-ACGTAGG\n>y\nACGTTACGTAGG\n>z\nACCT-ACGTAGC\n"
  }
}
```

**Response:**
```json
{
  "text": ">EMBOSS_001\nACSTtACGTAGS\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
