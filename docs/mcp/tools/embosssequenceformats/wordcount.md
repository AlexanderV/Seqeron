# wordcount

EMBOSS 6.6.0 wordcount: Counts the words of a given size in sequences, as wordcount of EMBOSS 6.6.0.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `wordcount` |
| **Method ID** | `EmbossProgramRunner.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 wordcount: the words of wordSize residues (default 4 for nucleic, 2 for protein sequences; words with the ambiguity code N / X are skipped) of all the sequences with their counts, the most frequent first (equal counts in the order of the hash table of the library), at least minCount. Equals the installed program on 300 runs (every input format of seqret, ranges, the output formats, the messages of the library; byte for byte) and 320 more with -outfile / -odirectory (file names, a file in a directory, a missing directory, a directory as the file name, stdout, stderr, /dev/null). B09 WP62, F281; WP112k, F457.

## Core Documentation Reference

- Source: [EmbossSequencePrograms.Report.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.Report.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: [generate_emboss_prog_report_oracle.py](../../../../scripts/alignment/generate_emboss_prog_report_oracle.py)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The text of the sequence file (any input format of seqret), or a sequence as letters. |
| `wordSize` | integer | No | The size of a word (-wordsize). |
| `minCount` | integer | No | The minimum count to report (-mincount, default 1). |
| `sequenceFormat` | string | No | The input format (-sformat1); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file). |
| `sequenceValue` | string | No | The USA of the sequence input (-sequence) as the program reads it, instead of the text: [format::]file[begin:end:r], file:id, @list, asis::SEQUENCE. |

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
> Run wordcount on this input.

**Expected Tool Call:**
```json
{"tool": "wordcount", "arguments": {"sequence": ">a\nACGTACGTACGTTTTT\n", "wordSize": 3}}
```

**Response:**
```json
{"text": "TTT\t3\nCGT\t3\nACG\t3\nTAC\t2\nGTA\t2\nGTT\t1\n", "files": {}, "messages": []}
```

The output is the text the installed program writes.

## See Also

- [nucmer_clusters](nucmer_clusters.md) - the anchor-clustering stage of nucmer
