# infoalign

EMBOSS 6.6.0 infoalign: one line of information (lengths, gaps, identical / similar / different residues, change, weight) for each sequence of an alignment.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `infoalign` |
| **Method ID** | `Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.Infoalign` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 infoalign: one line for each sequence of an alignment with its USA, name, sequence length, alignment length, number of gap positions and of gaps, the number of residues identical to, similar to and different from the reference sequence (refseq: 0 = the consensus of the alignment built with plurality / identity and the matrix, or the number or the name of a sequence), the percentage of change and the weight of the sequence, and the description; only = true prints only the columns that are named, html writes an HTML table. A heading line is printed unless heading is false. Returns the text of out.txt. VERIFICATION: standard output, error stream, exit status and written files equal to the installed infoalign 6.6.0 on 298 of 300 recorded runs (2 end in a signal of the program: refused), every input format of seqret, all column switches, matrices. B09 WP109, F411.

## Core Documentation Reference

- Source: [EmbossPairwisePrograms.Infoalign.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Infoalign.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The text of the alignment (any input format of seqret, e.g. aligned FASTA, Clustal, MSF, Phylip, Stockholm), or sequences as text; the sequences of a set are padded with gaps to the longest one. |
| `refSeq` | string | No | The reference sequence (-refseq): 0 (the consensus, default), the number of a sequence in the set or its name. |
| `matrix` | string | No | The scoring matrix (-matrix): an EMBOSS matrix name (EBLOSUM62 default for protein, EDNAFULL for nucleic acids) or the name of a matrix file given in files. |
| `html` | boolean | No | Write an HTML table (-html). |
| `plurality` | number | No | The plurality of the consensus (-plurality; default half of the total weight). |
| `identity` | number | No | The identity needed for a consensus residue (-identity). |
| `only` | boolean | No | Only the columns that are switched on explicitly (-only). |
| `heading` | boolean | No | The heading line (-heading). |
| `usa` | boolean | No | The USA of the sequence (-usa). |
| `name` | boolean | No | The name of the sequence (-name). |
| `seqLength` | boolean | No | The length of the sequence (-seqlength). |
| `alignLength` | boolean | No | The length of the alignment (-alignlength). |
| `gaps` | boolean | No | The number of gap positions (-gaps). |
| `gapCount` | boolean | No | The number of gaps (-gapcount). |
| `idCount` | boolean | No | The number of identical residues (-idcount). |
| `simCount` | boolean | No | The number of similar residues (-simcount). |
| `diffCount` | boolean | No | The number of different residues (-diffcount). |
| `change` | boolean | No | The percentage of change (-change). |
| `weight` | boolean | No | The weight of the sequence (-weight). |
| `description` | boolean | No | The description of the sequence (-description). |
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

### Example 1: Three aligned proteins

**Tool Call:**
```json
{
  "tool": "infoalign",
  "arguments": {
    "sequences": ">a first\nMKV-LAAGIV\n>b second\nMKVALAAGIV\n>c third\nMRV-LSAGIL\n"
  }
}
```

**Response:**
```json
{
  "text": "# USA             Name        SeqLen\tAlignLen\tGaps\tGapLen\tIdent\tSimilar\tDiffer\t% Change\tWeight\tDescription\nfasta::sequence.dat:a\ta             9\t10\t1\t1\t9\t0\t0\t10.000000\t1.000000\tfirst\nfasta::sequence.dat:b\tb             10\t10\t0\t0\t9\t0\t1\t10.000000\t1.000000\tsecond\nfasta::sequence.dat:c\tc             9\t10\t1\t1\t6\t3\t0\t40.000000\t1.000000\tthird\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
