# cons

EMBOSS 6.6.0 cons: the consensus sequence of a multiple alignment.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `cons` |
| **Method ID** | `Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.Cons` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 cons (installed as em_cons): the consensus sequence of a multiple alignment: for every column the residue whose score (matrix datafile: EBLOSUM62 for protein, EDNAFULL for nucleic acids, weighted by the sequence weights) is at least plurality (default half the total weight); a column below it gets N / X (the consensus is written in lower case where the column holds less than setcase of the weight, upper case otherwise; identity requires that many identical residues for an upper-case letter). The result is the sequence with the name name (default 'consensus') in the output format outputFormat. Returns the text of the sequence output. VERIFICATION: standard output, error stream, exit status and written files equal to the installed program on 295 of 300 recorded runs (5 end in a signal of the program: refused), every input format of seqret, matrices, plurality, identity and setcase values. B09 WP109, F412.

## Core Documentation Reference

- Source: [EmbossPairwisePrograms.Cons.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Cons.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The text of the alignment (any input format of seqret, e.g. aligned FASTA, Clustal, MSF, Phylip, Stockholm), or sequences as text; the sequences of a set are padded with gaps to the longest one. |
| `matrix` | string | No | The scoring matrix (-datafile): an EMBOSS matrix name (EBLOSUM62 default for protein, EDNAFULL for nucleic acids) or the name of a matrix file given in files. |
| `plurality` | number | No | The plurality, the score a residue needs for the consensus (-plurality; default half of the total weight). |
| `identity` | integer | No | The number of identical residues needed for an upper-case letter (-identity, default 0). |
| `setcase` | number | No | The weight below which the consensus is in lower case (-setcase; default half of the total weight). |
| `name` | string | No | The name of the consensus sequence (-name). |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
| `outputFormat` | string | No | The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret. |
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

### Example 1: Consensus of three aligned proteins

**Tool Call:**
```json
{
  "tool": "cons",
  "arguments": {
    "sequences": ">a first\nMKV-LAAGIV\n>b second\nMKVALAAGIV\n>c third\nMRV-LSAGIL\n"
  }
}
```

**Response:**
```json
{
  "text": ">EMBOSS_001\nMKVxLAAGIV\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
