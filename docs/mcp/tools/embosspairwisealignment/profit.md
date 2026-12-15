# profit

EMBOSS 6.6.0 profit: scans sequences with a profile made by prophecy and reports the best scoring window of every sequence.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `profit` |
| **Method ID** | `Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwiseProgramRunner.Run("profit")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 profit: scans every sequence with a profile made by prophecy (a Frequency profile with its consensus and threshold, or a Gribskov or Henikoff position-specific matrix) and reports the best scoring window of every sequence: the score of the window as a percent of the best possible score (Max_score of the profile) and its position. The profile is infile (the text of the profile file as prophecy writes it, or a name given in files). The result text is the report (out.txt; the messages of the scan go to the error stream of the program and are returned in messages). A profile that the program cannot read (unknown type line, missing matrix, a header line out of order, too few matrix columns) is reported as an error with the text of the program; the runs where the program itself reads outside its arrays (a residue that is not a letter in the window of a simple profile, a sequence shorter than the profile with a zero best score) are refused. VERIFICATION: standard output, error stream, exit status and written files equal to the installed profit 6.6.0 on 320 recorded runs (profiles of the three types made by the installed prophecy and damaged in part of the runs, every input format of seqret, the messages of the library). B09 WP111, F439.

## Core Documentation Reference

- Source: [EmbossPairwisePrograms.Profiles.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Profiles.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `profile` | string | Yes | The text of the profile file (-infile) as prophecy writes it (the first line that is not empty and does not start with # or ! is the type: Simple, Gribskov or Henikoff). |
| `sequences` | string | Yes | The text of the sequences to scan (-sequence: any input format of seqret), or a sequence as letters. |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper, -snucleotide -sprotein, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The text of the main output of the program (the report file out.txt, or the data file of the graph). |
| `files` | object | The other files the program wrote, by name. |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequences (or the profile) cannot be empty |
| 1002 | The program died: the messages of the library (a value it refuses, an input no reader reads), or an input on which the reference program ends in a signal (refused) |

## Examples

### Example 1: Two sequences scanned with a Gribskov profile

**Tool Call:**
```json
{
  "tool": "profit",
  "arguments": {
    "profile": "# Gribskov Protein Profile\n# Columns are amino acids A->Z\n# Last column is indel penalty\n# Rows are alignment positions 1->n\nGribskov\nName\t\tdemo\nMatrix\t\tpprofile\nLength\t\t22\nMax_score\t314.00\nThreshold\t75\nGap_open\t3.00\nGap_extend\t0.30\nConsensus\tMKTAYIAKQRQISFVKSHFSRQ\n0.00 0.00 -6.00 -4.00 -2.00 5.00 -3.00 -3.00 6.00 0.00 2.00 12.00 15.00 -3.00 0.00 -2.00 0.00 2.00 -3.00 0.00 0.00 6.00 -3.00 0.00 -1.00 0.00 4.55 4.55\n0.00 0.00 -6.00 3.00 3.00 -6.00 -1.00 1.00 -2.00 0.00 15.00 -3.00 2.00 4.00 0.00 1.00 4.00 8.00 2.00 2.00 0.00 -2.00 1.00 0.00 -6.00 0.00 4.55 4.55\n4.00 0.00 3.00 2.00 2.00 -3.00 4.50 -1.25 1.25 0.00 2.00 -1.75 -0.75 2.25 0.00 3.25 -1.00 -0.50 6.00 12.00 0.00 1.25 -3.75 0.00 -3.25 0.00 4.55 4.55\n15.00 0.00 3.00 3.00 3.00 -5.00 6.00 -1.00 0.00 0.00 0.00 -1.00 0.00 2.00 0.00 5.00 2.00 -3.00 4.00 4.00 0.00 2.00 -8.00 0.00 -3.00 0.00 4.55 4.55\n-3.50 0.00 7.25 -6.25 -5.25 13.50 -6.00 2.00 2.25 0.00 -6.00 5.25 0.50 -2.00 0.00 -7.50 -6.50 -5.75 -3.75 -3.00 0.00 -0.25 11.25 0.00 14.50 0.00 4.55 4.55\n-0.25 0.00 -0.50 -2.75 -2.25 7.50 -3.50 -2.75 13.25 0.00 -2.25 9.75 7.50 -3.25 0.00 -2.25 -2.50 -3.25 -1.75 1.25 0.00 10.25 -2.50 0.00 1.50 0.00 4.55 4.55\n15.00 0.00 3.00 3.00 3.00 -5.00 6.00 -1.00 0.00 0.00 0.00 -1.00 0.00 2.00 0.00 5.00 2.00 -3.00 4.00 4.00 0.00 2.00 -8.00 0.00 -3.00 0.00 4.55 4.55\n0.00 0.00 -6.00 3.00 3.00 -6.00 -1.00 1.00 -2.00 0.00 15.00 -3.00 2.00 4.00 0.00 1.00 4.00 8.00 2.00 2.00 0.00 -2.00 1.00 0.00 -6.00 0.00 4.55 4.55\n2.00 0.00 -6.00 6.00 6.00 -8.00 2.00 6.00 -3.00 0.00 4.00 -1.00 0.00 4.00 0.00 3.00 15.00 4.00 -1.00 -1.00 0.00 -2.00 -5.00 0.00 -6.00 0.00 4.55 4.55\n-3.00 0.00 -3.00 0.00 0.00 -5.00 -3.00 5.00 -3.00 0.00 8.00 -4.00 2.00 1.00 0.00 3.00 4.00 15.00 1.00 -1.00 0.00 -3.00 13.00 0.00 -6.00 0.00 4.55 4.55\n1.25 0.00 -4.75 5.50 5.50 -6.25 1.00 8.25 -3.00 0.00 3.25 -1.25 -0.75 4.25 0.00 2.75 12.75 4.25 -1.25 -1.00 0.00 -2.25 -4.00 0.00 -3.75 0.00 4.55 4.55\n0.50 0.00 2.00 -2.00 -2.00 5.00 -1.75 -3.00 14.00 0.00 -2.00 8.00 6.00 -3.00 0.00 -1.25 -2.75 -3.00 -1.00 2.00 0.00 12.00 -5.75 0.00 0.50 0.00 4.55 4.55\n4.00 0.00 6.00 2.00 2.00 -3.00 6.00 -2.00 -1.00 0.00 2.00 -4.00 -3.00 3.00 0.00 4.00 -1.00 1.00 15.00 3.00 0.00 -1.00 3.00 0.00 -4.00 0.00 4.55 4.55\n-5.00 0.00 -1.00 -10.00 -6.00 15.00 -6.00 -1.00 6.00 0.00 -6.00 12.00 5.00 -5.00 0.00 -6.00 -8.00 -5.00 -3.00 -3.00 0.00 2.00 12.00 0.00 13.00 0.00 4.55 4.55\n2.00 0.00 2.00 -2.00 -2.00 2.00 2.00 -3.00 11.00 0.00 -2.00 8.00 6.00 -3.00 0.00 1.00 -2.00 -3.00 -1.00 2.00 0.00 15.00 -8.00 0.00 -1.00 0.00 4.55 4.55\n-0.75 0.00 -5.25 2.25 2.25 -5.75 -1.50 2.00 -2.25 0.00 13.25 -3.25 2.00 3.25 0.00 1.50 4.00 9.75 1.75 1.25 0.00 -2.25 4.00 0.00 -6.00 0.00 4.55 4.55\n4.00 0.00 6.00 2.00 2.00 -3.00 6.00 -2.00 -1.00 0.00 2.00 -4.00 -3.00 3.00 0.00 4.00 -1.00 1.00 15.00 3.00 0.00 -1.00 3.00 0.00 -4.00 0.00 4.55 4.55\n-1.00 0.00 -1.00 4.00 4.00 -1.00 -2.00 15.00 -3.00 0.00 1.00 -2.00 -3.00 5.00 0.00 2.00 6.00 5.00 -2.00 -1.00 0.00 -3.00 -1.00 0.00 3.00 0.00 4.55 4.55\n-5.00 0.00 -1.00 -10.00 -6.00 15.00 -6.00 -1.00 6.00 0.00 -6.00 12.00 5.00 -5.00 0.00 -6.00 -8.00 -5.00 -3.00 -3.00 0.00 2.00 12.00 0.00 13.00 0.00 4.55 4.55\n4.00 0.00 5.00 2.00 2.00 -3.00 5.50 -1.75 -0.25 0.00 2.00 -3.25 -2.25 2.75 0.00 3.75 -1.00 0.50 12.00 6.00 0.00 -0.25 0.75 0.00 -3.75 0.00 4.55 4.55\n-3.00 0.00 -3.00 0.00 0.00 -5.00 -3.00 5.00 -3.00 0.00 8.00 -4.00 2.00 1.00 0.00 3.00 4.00 15.00 1.00 -1.00 0.00 -3.00 13.00 0.00 -6.00 0.00 4.55 4.55\n1.50 0.00 -6.00 5.25 5.25 -7.50 1.25 4.75 -2.75 0.00 6.75 -1.50 0.50 4.00 0.00 2.50 12.25 5.00 -0.25 -0.25 0.00 -2.00 -3.50 0.00 -6.00 0.00 4.55 4.55\n",
    "sequences": ">query\nGGMKTAYIAKQRQISFVKSHFSRQLL\n>other\nAAMKSAYLAKQRQISFVRSHFSRKAA\n"
  }
}
```

**Response:**
```json
{
  "text": "# PROF scan using Gribskov profile demo\n# Scores >= threshold 75 (max score 314.00)\n#\nquery 3 Percentage: 100\nother 3 Percentage: 94\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
