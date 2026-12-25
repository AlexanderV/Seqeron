# shuffleseq

EMBOSS 6.6.0 shuffleseq: Shuffles sequences keeping their composition, as shuffleseq of EMBOSS 6.6.0.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossSequenceFormats |
| **Tool Name** | `shuffleseq` |
| **Method ID** | `EmbossProgramRunner.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 shuffleseq: every sequence is written shuffle times with its residues in random order (a random number for every position, then the Shell sort of the positions by it: ajStrRandom of the EMBOSS library); the random numbers are ajRandomDouble (Wichmann-Hill with the 101-term lagged generator of ajmath.c), seeded from the microseconds of the clock. Equals the installed program on 300 runs (every input format of seqret, ranges, the output formats, the messages of the library; byte for byte). B09 WP62, F281.

## Core Documentation Reference

- Source: [EmbossSequencePrograms.Random.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.SequenceFormats/EmbossSequencePrograms.Random.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
- Oracle: [generate_emboss_prog_random_oracle.py](../../../../scripts/alignment/generate_emboss_prog_random_oracle.py)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The text of the sequence file (any input format of seqret), or a sequence as letters. |
| `shuffle` | integer | No | The number of shuffles of every sequence (-shuffle, default 1). |
| `microseconds` | integer | No | The microseconds of the clock when the random number generator is seeded (the seed is microseconds % 9999 + 1; the program takes them from the clock of the machine): the same value gives the same sequences. Default: the clock. |
| `sequenceFormat` | string | No | The input format (-sformat1); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes. |
| `outputFormat` | string | No | The sequence output format (-osformat): fasta (default), embl, genbank, gcg, nbrf, ig, raw, msf, clustal, phylip, nexus, ... every format of seqret. |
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
> Run shuffleseq on this input.

**Expected Tool Call:**
```json
{"tool": "shuffleseq", "arguments": {"sequence": ">s1 d\nACGTACGTACGTAAAACCCGGGTTT\n", "shuffle": 2, "microseconds": 7}}
```

**Response:**
```json
{"text": ">s1 d\nAGGCTCGTCCGAATTGTTCAGACAA\n>s1 d\nAACGAAATCCCAGTGTGGTTCATGC\n", "files": {}, "messages": []}
```

The output is the text the installed program writes.

## See Also

- [nucmer_clusters](nucmer_clusters.md) - the anchor-clustering stage of nucmer
