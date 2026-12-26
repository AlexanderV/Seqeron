# nthseqset

EMBOSS 6.6.0 nthseqset: Writes the n-th set of sequences of an input of several sets, as nthseqset of EMBOSS 6.6.0.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `nthseqset` |
| **Method ID** | `EmbossProgramRunner.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 nthseqset: the sets of the input (a file of several alignments: phylip, nexus ... or one set of all the sequences of the file) are counted and the number-th is written; with fewer sets the library reports 'No such sequence set - only N sequence sets were input.'; with -feature the features of the members are written into the sequence file (a format that has features, no featureUfo) or to a feature file that is returned in files. Equals the installed program on 300 runs (every input format of seqret, ranges, the output formats, the messages of the library; byte for byte) and on 359 more with -feature (feature input and output qualifiers) and on 320 more with -outseq / -osdirectory (directories, missing directory, directory as file name). B09 WP62, F281; WP112j, F456; WP112k, F457.

## Core Documentation Reference

- Source: [EmbossSequencePrograms.Sets.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.Sets.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: [generate_emboss_prog_report_oracle.py](../../../../scripts/alignment/generate_emboss_prog_report_oracle.py)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The text of the sequence file (any input format of seqret), or a sequence as letters. |
| `number` | integer | No | The number of the set (-number, default 1). |
| `sequenceFormat` | string | No | The input format (-sformat1); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes. |
| `outputFormat` | string | No | The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file). |
| `sequenceValue` | string | No | The USA of the sequence input (-sequence) as the program reads it, instead of the text: [format::]file[begin:end:r], file:id, @list, asis::SEQUENCE. |
| `feature` | boolean | No | Use the features of the sequences (-feature): they are written into the sequence file (a format that has features, no featureUfo) or to a feature file that is returned in files (default name stdout.gff; featureFormat, featureFile, featureDirectory, featureUfo set the format, name, directory and UFO). B09 WP112j, F456. |
| `featureFormat` | string | No | The format of the feature file (-offormat; default gff): gff3 gff2 gff embl genbank swiss pir tagseq bed dasgff debug ...; an unknown name is written as gff3 with the library's messages. |
| `featureFile` | string | No | The name of the feature file (-ofname; default: the name of the sequence output and the feature format as typed). |
| `featureDirectory` | string | No | The directory of the feature file (-ofdirectory). |
| `featureUfo` | string | No | The UFO of the feature output (-oufo): [format::]file. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The standard output of the program (the sequences) or the text of its output file. |
| `files` | object | The files the program wrote, by name. |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequence cannot be empty |
| 1001 | The program died: the messages of the library (a value it refuses, an input no reader reads, a sequence of the wrong kind) |
| 1001 | An input on which the reference program never stops or dies by a fault is refused |

## Examples

### Example 1: A run on a small input

**User Prompt:**
> Run nthseqset on this input.

**Expected Tool Call:**
```json
{"tool": "nthseqset", "arguments": {"sequence": ">a\nAC\n>b\nGT\n", "number": 1}}
```

**Response:**
```json
{"text": ">a\nAC\n>b\nGT\n", "files": {}, "messages": []}
```

The output is the text the installed program writes.

## See Also

- [nucmer_clusters](nucmer_clusters.md) - the anchor-clustering stage of nucmer
