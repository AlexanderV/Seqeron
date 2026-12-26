# tranalign

EMBOSS 6.6.0 tranalign: puts the gaps of an aligned protein set into the nucleotide sequences that code for it.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `tranalign` |
| **Method ID** | `Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.Tranalign` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 tranalign: the nucleotide sequences (nucleotides, any number of sequences) are translated in the frames that contain the guide protein of the aligned protein set (proteins; the n-th protein is the guide of the n-th nucleotide sequence; a protein that is not found in a frame of its nucleotide sequence, a leading M excepted, is an error) and the gaps of the protein alignment are put into the nucleotide sequences codon by codon (genetic code table: 0 standard, 1 ... 33 as in transeq). The result is the aligned nucleotide set in outputFormat. More nucleotide sequences than guide proteins end in a segmentation fault of the program (refused). Returns the text of the sequence output. VERIFICATION: standard output, error stream, exit status and written files equal to the installed tranalign 6.6.0 on the recorded runs (see B09 WP109, F414), every input format of seqret, all genetic codes. B09 WP109, F414.

## Core Documentation Reference

- Source: [EmbossPairwisePrograms.Tranalign.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Tranalign.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `nucleotides` | string | Yes | The nucleotide sequences (-asequence; any input format of seqret), or as letters. |
| `proteins` | string | Yes | The aligned protein sequences (-bsequence; any input format of seqret), the guide proteins of the nucleotide sequences. |
| `table` | string | No | The genetic code (-table): 0 (standard), 1 (standard, alternative initiation), 2 ... 33 as in transeq. |
| `nucleotideFormat` | string | No | The input format of the nucleotide sequences (-sformat1); default: the program finds the format. |
| `proteinFormat` | string | No | The input format of the proteins (-sformat2); default: the program finds the format. |
| `nucleotideQualifiers` | string | No | Sequence input qualifiers of the nucleotide sequences as typed on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1, -sid1 name ... |
| `proteinQualifiers` | string | No | Sequence input qualifiers of the proteins as typed on the command line: -sbegin2 -send2 -sreverse2, -slower2 -supper2, -sid2 name ... |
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

### Example 1: Two coding sequences aligned through their proteins

**Tool Call:**
```json
{
  "tool": "tranalign",
  "arguments": {
    "nucleotides": ">n1\nATGAAAGTTCTG\n>n2\nATGAGAGTTTTG\n",
    "proteins": ">p1\nMK-VL\n>p2\nMR-VL\n"
  }
}
```

**Response:**
```json
{
  "text": ">n1\nATGAAA---GTTCTG\n>n2\nATGAGA---GTTTTG\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
