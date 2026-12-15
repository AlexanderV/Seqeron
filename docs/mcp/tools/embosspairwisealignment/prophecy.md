# prophecy

EMBOSS 6.6.0 prophecy: the profile (position-specific scoring matrix) of a multiple alignment, Frequency, Gribskov or Henikoff, as the file profit and prophet read.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `prophecy` |
| **Method ID** | `Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwiseProgramRunner.Run("prophecy")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 prophecy: builds the profile (position-specific scoring matrix) of a multiple alignment for profit and prophet. type F (Frequency, the simple profile: the consensus and the threshold of the consensus), G (Gribskov: the scores of every column are the weighted sum of the matrix rows of the residues of the column; the matrix is datafile, default Epprofile) or H (Henikoff: the weights follow the residue diversity of the column; the matrix is datafile, default EBLOSUM62). name is the name of the profile, threshold the percent of the best score that profit and prophet report, open and extension the gap penalties stored in the profile (rounded to 8 decimals as the program does). The result text is the profile file (out.txt, default name of the program is the base name of the alignment file with the extension .prophecy). A matrix that cannot be read, a single sequence for the simple profile and the other errors of the program are reported as an error with the text of the program. VERIFICATION: standard output, error stream, exit status and written files equal to the installed prophecy 6.6.0 on 320 recorded runs (every input format of seqret, the three profile types, matrices, thresholds, gap penalties, hexadecimal and overflowing numbers, the messages of the library). B09 WP111, F439.

## Core Documentation Reference

- Source: [EmbossPairwisePrograms.Profiles.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Profiles.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The text of the alignment (any input format of seqret, e.g. aligned FASTA, Clustal, MSF), or sequences as text; the simple (F) profile needs at least two sequences. |
| `profileType` | string | No | The profile type (-type): F (Frequency, default), G (Gribskov) or H (Henikoff). |
| `matrix` | string | No | The scoring matrix (-datafile): an EMBOSS data file name (Epprofile for type G, EBLOSUM62 otherwise; EBLOSUM30 ... EBLOSUM90, EPAM10 ... EPAM500 ...) or the name of a matrix file given in files. |
| `name` | string | No | The name of the profile (-name, default mymatrix). |
| `threshold` | integer | No | The threshold of the profile in percent (-threshold, 1 to 100, default 75). |
| `gapOpen` | number | No | The gap opening penalty stored in the profile (-open, default 3.0). |
| `gapExtend` | number | No | The gap extension penalty stored in the profile (-extension, default 0.3). |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper, -snucleotide -sprotein, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a matrix file, a file named by a USA, @file). |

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

### Example 1: A Gribskov profile of four sequences

**Tool Call:**
```json
{
  "tool": "prophecy",
  "arguments": {
    "sequences": ">seq1 first\nMKTAYIAKQRQISFVKSHFSRQ\n>seq2 second\nMKTAYLAKQRQISFVRSHFSRQ\n>seq3 third\nMKSAYIAKQRQVSFVKSHFSRK\n>seq4 fourth\nMKTAFIAKQRHISFVKSHFTRQ\n",
    "profileType": "G",
    "name": "demo"
  }
}
```

**Response:**
```json
{
  "text": "# Gribskov Protein Profile\n# Columns are amino acids A->Z\n# Last column is indel penalty\n# Rows are alignment positions 1->n\nGribskov\nName\t\tdemo\nMatrix\t\tpprofile\nLength\t\t22\nMax_score\t314.00\nThreshold\t75\nGap_open\t3.00\nGap_extend\t0.30\nConsensus\tMKTAYIAKQRQISFVKSHFSRQ\n0.00 0.00 -6.00 -4.00 -2.00 5.00 -3.00 -3.00 6.00 0.00 2.00 12.00 15.00 -3.00 0.00 -2.00 0.00 2.00 -3.00 0.00 0.00 6.00 -3.00 0.00 -1.00 0.00 4.55 4.55\n0.00 0.00 -6.00 3.00 3.00 -6.00 -1.00 1.00 -2.00 0.00 15.00 -3.00 2.00 4.00 0.00 1.00 4.00 8.00 2.00 2.00 0.00 -2.00 1.00 0.00 -6.00 0.00 4.55 4.55\n4.00 0.00 3.00 2.00 2.00 -3.00 4.50 -1.25 1.25 0.00 2.00 -1.75 -0.75 2.25 0.00 3.25 -1.00 -0.50 6.00 12.00 0.00 1.25 -3.75 0.00 -3.25 0.00 4.55 4.55\n15.00 0.00 3.00 3.00 3.00 -5.00 6.00 -1.00 0.00 0.00 0.00 -1.00 0.00 2.00 0.00 5.00 2.00 -3.00 4.00 4.00 0.00 2.00 -8.00 0.00 -3.00 0.00 4.55 4.55\n-3.50 0.00 7.25 -6.25 -5.25 13.50 -6.00 2.00 2.25 0.00 -6.00 5.25 0.50 -2.00 0.00 -7.50 -6.50 -5.75 -3.75 -3.00 0.00 -0.25 11.25 0.00 14.50 0.00 4.55 4.55\n-0.25 0.00 -0.50 -2.75 -2.25 7.50 -3.50 -2.75 13.25 0.00 -2.25 9.75 7.50 -3.25 0.00 -2.25 -2.50 -3.25 -1.75 1.25 0.00 10.25 -2.50 0.00 1.50 0.00 4.55 4.55\n15.00 0.00 3.00 3.00 3.00 -5.00 6.00 -1.00 0.00 0.00 0.00 -1.00 0.00 2.00 0.00 5.00 2.00 -3.00 4.00 4.00 0.00 2.00 -8.00 0.00 -3.00 0.00 4.55 4.55\n0.00 0.00 -6.00 3.00 3.00 -6.00 -1.00 1.00 -2.00 0.00 15.00 -3.00 2.00 4.00 0.00 1.00 4.00 8.00 2.00 2.00 0.00 -2.00 1.00 0.00 -6.00 0.00 4.55 4.55\n2.00 0.00 -6.00 6.00 6.00 -8.00 2.00 6.00 -3.00 0.00 4.00 -1.00 0.00 4.00 0.00 3.00 15.00 4.00 -1.00 -1.00 0.00 -2.00 -5.00 0.00 -6.00 0.00 4.55 4.55\n-3.00 0.00 -3.00 0.00 0.00 -5.00 -3.00 5.00 -3.00 0.00 8.00 -4.00 2.00 1.00 0.00 3.00 4.00 15.00 1.00 -1.00 0.00 -3.00 13.00 0.00 -6.00 0.00 4.55 4.55\n1.25 0.00 -4.75 5.50 5.50 -6.25 1.00 8.25 -3.00 0.00 3.25 -1.25 -0.75 4.25 0.00 2.75 12.75 4.25 -1.25 -1.00 0.00 -2.25 -4.00 0.00 -3.75 0.00 4.55 4.55\n0.50 0.00 2.00 -2.00 -2.00 5.00 -1.75 -3.00 14.00 0.00 -2.00 8.00 6.00 -3.00 0.00 -1.25 -2.75 -3.00 -1.00 2.00 0.00 12.00 -5.75 0.00 0.50 0.00 4.55 4.55\n4.00 0.00 6.00 2.00 2.00 -3.00 6.00 -2.00 -1.00 0.00 2.00 -4.00 -3.00 3.00 0.00 4.00 -1.00 1.00 15.00 3.00 0.00 -1.00 3.00 0.00 -4.00 0.00 4.55 4.55\n-5.00 0.00 -1.00 -10.00 -6.00 15.00 -6.00 -1.00 6.00 0.00 -6.00 12.00 5.00 -5.00 0.00 -6.00 -8.00 -5.00 -3.00 -3.00 0.00 2.00 12.00 0.00 13.00 0.00 4.55 4.55\n2.00 0.00 2.00 -2.00 -2.00 2.00 2.00 -3.00 11.00 0.00 -2.00 8.00 6.00 -3.00 0.00 1.00 -2.00 -3.00 -1.00 2.00 0.00 15.00 -8.00 0.00 -1.00 0.00 4.55 4.55\n-0.75 0.00 -5.25 2.25 2.25 -5.75 -1.50 2.00 -2.25 0.00 13.25 -3.25 2.00 3.25 0.00 1.50 4.00 9.75 1.75 1.25 0.00 -2.25 4.00 0.00 -6.00 0.00 4.55 4.55\n4.00 0.00 6.00 2.00 2.00 -3.00 6.00 -2.00 -1.00 0.00 2.00 -4.00 -3.00 3.00 0.00 4.00 -1.00 1.00 15.00 3.00 0.00 -1.00 3.00 0.00 -4.00 0.00 4.55 4.55\n-1.00 0.00 -1.00 4.00 4.00 -1.00 -2.00 15.00 -3.00 0.00 1.00 -2.00 -3.00 5.00 0.00 2.00 6.00 5.00 -2.00 -1.00 0.00 -3.00 -1.00 0.00 3.00 0.00 4.55 4.55\n-5.00 0.00 -1.00 -10.00 -6.00 15.00 -6.00 -1.00 6.00 0.00 -6.00 12.00 5.00 -5.00 0.00 -6.00 -8.00 -5.00 -3.00 -3.00 0.00 2.00 12.00 0.00 13.00 0.00 4.55 4.55\n4.00 0.00 5.00 2.00 2.00 -3.00 5.50 -1.75 -0.25 0.00 2.00 -3.25 -2.25 2.75 0.00 3.75 -1.00 0.50 12.00 6.00 0.00 -0.25 0.75 0.00 -3.75 0.00 4.55 4.55\n-3.00 0.00 -3.00 0.00 0.00 -5.00 -3.00 5.00 -3.00 0.00 8.00 -4.00 2.00 1.00 0.00 3.00 4.00 15.00 1.00 -1.00 0.00 -3.00 13.00 0.00 -6.00 0.00 4.55 4.55\n1.50 0.00 -6.00 5.25 5.25 -7.50 1.25 4.75 -2.75 0.00 6.75 -1.50 0.50 4.00 0.00 2.50 12.25 5.00 -0.25 -0.25 0.00 -2.00 -3.50 0.00 -6.00 0.00 4.55 4.55\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
