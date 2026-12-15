# splitsource

EMBOSS 6.6.0 splitsource: a sequence of its own for every source feature of every sequence, named name_count_begin-end, with the tags organism, strain and clone of the feature in the description.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `splitsource` |
| **Method ID** | `Seqeron.Genomics.Emboss.SequenceFormats.EmbossSequencePrograms.Splitsource` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 splitsource: every feature of the key source of every sequence gives a sequence of its own (the residues of the feature, named name_count_begin-end where count numbers the source features of the whole input and the positions are those of the original sequence; the description starts with the tags organism, strain and clone of the feature, as organism="..." ). A sequence with no feature table (fasta ...) is refused as the program dies by a segmentation fault there; a source feature that starts before the sequence (-sbegin) makes the program run for ever and is refused; a source feature that ends behind the sequence copies the bytes of the heap behind it (undefined: zeros, stale bytes, or an invalid read) and is refused. With -feature the features that overlap a piece are moved to its start and cut to its length and written to the feature output. Equals the installed program on 320 runs (entries with source features in every format that has features, ranges, the output formats, the feature output; byte for byte). B09 WP112j, F456.

## Core Documentation Reference

- Source: [EmbossSequencePrograms.SetOutput.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.SetOutput.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The text of the sequence file (an entry of a format that has features: embl, genbank, gff, ...), or a sequence as letters. |
| `sequenceFormat` | string | No | The input format (-sformat1); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes, -ufo1 / -fformat1 / -fopenfile1 (the feature input). |
| `outputFormat` | string | No | The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file). |
| `sequenceValue` | string | No | The USA of the sequence input (-sequence) as the program reads it, instead of the text: [format::]file[begin:end:r], file:id, @list, asis::SEQUENCE. |
| `feature` | boolean | No | Retain the feature information (-feature): the features of the pieces are written into the sequence file (a format that has features, no featureUfo) or to a feature file that is returned in files (default name stdout.gff; featureFormat, featureFile, featureDirectory, featureUfo set the format, name, directory and UFO). |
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

### Example 1: An entry with two source features

**Tool Call:**
```json
{
  "tool": "splitsource",
  "arguments": {
    "sequence": "ID   TEST1; SV 1; linear; genomic DNA; STD; UNC; 40 BP.\nXX\nAC   TEST1;\nXX\nDE   test entry\nXX\nFH   Key             Location/Qualifiers\nFH\nFT   source          1..40\nFT                   /organism=\"Homo sapiens\"\nFT                   /strain=\"K-12\"\nFT   CDS             7..30\nFT                   /gene=\"abc\"\nFT   source          11..25\nFT                   /organism=\"Mus musculus\"\nFT                   /clone=\"pUC19\"\nXX\nSQ   Sequence 40 BP; 11 A; 9 C; 9 G; 11 T; 0 other;\n     atggccattg taatgggccg ctgaaagggt gcccgatagc                               40\n//\n"
  }
}
```

**Response:**
```json
{
  "text": ">TEST1_1_1-40 organism=\"Homo sapiens\" strain=\"K-12\" test entry\natggccattgtaatgggccgctgaaagggtgcccgatagc\n>TEST1_2_11-25 organism=\"Mus musculus\" clone=\"pUC19\" test entry\ntaatgggccgctgaa\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
