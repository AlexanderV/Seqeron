# splitter

EMBOSS 6.6.0 splitter: Splits sequences into smaller sequences, as splitter of EMBOSS 6.6.0.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `splitter` |
| **Method ID** | `EmbossProgramRunner.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 splitter: the pieces of size residues (overlapping by overlap; addOverlap puts the overlap on top of the size) are named name_begin-end and keep the description; with -feature the features of the sequence that overlap a piece are moved to its start and cut to its length (the positions are unsigned as in the program) and written to the feature output file. Equals the installed program on 320 runs (every input format of seqret, ranges, the output formats, the messages of the library; byte for byte) and on 440 more with -feature. B09 WP61, F280; WP112d, F452.

## Core Documentation Reference

- Source: [EmbossSequencePrograms.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: [generate_emboss_prog_seq_oracle.py](../../../../scripts/alignment/generate_emboss_prog_seq_oracle.py)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The text of the sequence file (any input format of seqret), or a sequence as letters. |
| `size` | integer | No | The size of the pieces (-size, default 10000). |
| `overlap` | integer | No | The overlap of the pieces (-overlap, default 0; at most size - 1). |
| `addOverlap` | boolean | No | The overlap is added to the pieces (-addoverlap). (default: false) |
| `sequenceFormat` | string | No | The input format (-sformat1); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes. |
| `outputFormat` | string | No | The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file). |
| `sequenceValue` | string | No | The USA of the sequence input (-sequence) as the program reads it, instead of the text: [format::]file[begin:end:r], file:id, @list, asis::SEQUENCE. |
| `feature` | boolean | No | Use the features of the sequences (-feature): they are read with the sequences and written to the sequence file (a format that has features, no featureUfo) or to a feature file that is returned in files (default name stdout.gff; featureFormat, featureFile, featureDirectory, featureUfo set the format, name, directory and UFO). B09 WP112d, F452. |
| `featureFormat` | string | No | The format of the feature file (-offormat; default gff): gff3 gff2 gff embl genbank swiss pir tagseq bed dasgff debug ...; an unknown name is written as gff3 with the library's messages. |
| `featureFile` | string | No | The name of the feature file (-ofname; default: the name of the sequence output and the feature format as typed). |
| `featureDirectory` | string | No | The directory of the feature file (-ofdirectory). |
| `featureUfo` | string | No | The UFO of the feature output (-oufo): [format::]file. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The standard output of the program: the sequences written to the standard output. |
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
> Run splitter on this sequence.

**Expected Tool Call:**
```json
{"tool": "splitter", "arguments": {"sequence": ">s1 d\nACGTACGTACGTACGTACGT\n", "size": 8}}
```

**Response:**
```json
{"text": ">s1_1-8 d\nACGTACGT\n>s1_9-16 d\nACGTACGT\n>s1_17-20 d\nACGT\n", "files": {}, "messages": []}
```

The output is the text the installed program writes.

## See Also

- [nucmer_clusters](nucmer_clusters.md) - the anchor-clustering stage of nucmer
