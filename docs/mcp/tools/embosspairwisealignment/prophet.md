# prophet

EMBOSS 6.6.0 prophet: aligns sequences to a Gribskov or Henikoff profile made by prophecy.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `prophet` |
| **Method ID** | `Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwiseProgramRunner.Run("prophet")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 prophet: aligns every sequence to a Gribskov or Henikoff profile (made by prophecy) with the dynamic programming of the profile (gap opening and extension penalties gapOpen / gapExtend, default 1.0 each, 0 to 100) and writes the alignments of the consensus of the profile and the sequence in the alignment format alignFormat (every -aformat of EMBOSS, default simple). The profile is infile (the text of the profile file as prophecy writes it). The result text is the alignment (out.txt). The Frequency (Simple) profile is not accepted by the program. A profile that the program cannot read is reported as an error with the text of the program; the runs where the program reads outside its arrays (an empty profile, a consensus shorter than the profile length, a profile with no length) are refused. VERIFICATION: standard output, error stream, exit status and written files equal to the installed prophet 6.6.0 on 320 recorded runs (profiles of the types G and H made by the installed prophecy and damaged in part of the runs, every alignment format, every input format of seqret, the messages of the library). B09 WP111, F439.

## Core Documentation Reference

- Source: [EmbossPairwisePrograms.Profiles.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Profiles.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `profile` | string | Yes | The text of the profile file (-infile) as prophecy writes it (type Gribskov or Henikoff). |
| `sequences` | string | Yes | The text of the sequences to align (-sequence: any input format of seqret), or a sequence as letters. |
| `gapOpen` | number | No | The gap opening penalty (-gapopen, 0 to 100, default 1.0). |
| `gapExtend` | number | No | The gap extension penalty (-gapextend, 0 to 100, default 1.0). |
| `alignFormat` | string | No | The alignment format (-aformat, default simple): simple, pair, fasta, msf, clustal, mega, nexus, phylip, selex, treecon, markx0 ... markx10, match, multiple, score, srs, tcoffee, unknown, sam, ... |
| `alignWidth` | integer | No | The residues per line of the alignment (-awidth). |
| `alignQualifiers` | string | No | Alignment qualifiers as typed on the command line: -aaccshow -adesshow -ausashow -aglobal. |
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

### Example 1: Two sequences aligned to a Henikoff profile

**Tool Call:**
```json
{
  "tool": "prophet",
  "arguments": {
    "profile": "# Henikoff Protein Profile\n# Columns are amino acids A->Z\n# Last column is indel penalty\n# Rows are alignment positions 1->n\nHenikoff\nName\t\tdemo\nMatrix\t\tEBLOSUM62\nLength\t\t22\nMax_score\t40.17\nThreshold\t75\nGap_open\t3.00\nGap_extend\t0.30\nConsensus\tMKTAYIAKQRQISFVKSHFSRQ\n-0.25 0.00 -0.25 -0.75 -0.50 0.00 -0.75 -0.50 0.25 0.00 -0.25 0.50 1.25 -0.50 0.00 -0.50 0.00 -0.25 -0.25 -0.25 0.00 0.25 -0.25 0.00 -0.25 0.00 3.33 3.33\n-0.25 0.00 -0.75 -0.25 0.25 -0.75 -0.50 -0.25 -0.75 0.00 1.25 -0.50 -0.25 0.00 0.00 -0.25 0.25 0.50 0.00 -0.25 0.00 -0.50 -0.75 0.00 -0.50 0.00 3.33 3.33\n0.50 0.00 -0.67 -0.17 -0.17 -1.33 -0.33 -0.83 -1.17 0.00 -0.17 -1.17 -0.67 0.50 0.00 -0.67 -0.17 -0.67 2.17 1.33 0.00 -1.00 -1.83 0.00 -1.33 0.00 3.33 3.33\n1.00 0.00 0.00 -0.50 -0.25 -0.50 0.00 -0.50 -0.25 0.00 -0.25 -0.25 -0.25 -0.50 0.00 -0.25 -0.25 -0.25 0.25 0.00 0.00 0.00 -0.75 0.00 -0.50 0.00 3.33 3.33\n-1.33 0.00 -1.33 -2.00 -1.83 3.50 -2.00 -0.17 -0.17 0.00 -1.83 -0.17 -0.17 -1.83 0.00 -2.50 -1.67 -1.83 -1.33 -1.33 0.00 -0.67 0.83 0.00 2.67 0.00 3.33 3.33\n-0.67 0.00 -0.67 -2.50 -2.00 0.00 -2.67 -2.00 1.67 0.00 -1.50 2.33 1.17 -2.00 0.00 -2.00 -1.50 -1.50 -1.33 -0.67 0.00 1.00 -1.50 0.00 -0.67 0.00 3.33 3.33\n1.00 0.00 0.00 -0.50 -0.25 -0.50 0.00 -0.50 -0.25 0.00 -0.25 -0.25 -0.25 -0.50 0.00 -0.25 -0.25 -0.25 0.25 0.00 0.00 0.00 -0.75 0.00 -0.50 0.00 3.33 3.33\n-0.25 0.00 -0.75 -0.25 0.25 -0.75 -0.50 -0.25 -0.75 0.00 1.25 -0.50 -0.25 0.00 0.00 -0.25 0.25 0.50 0.00 -0.25 0.00 -0.50 -0.75 0.00 -0.50 0.00 3.33 3.33\n-0.25 0.00 -0.75 0.00 0.50 -0.75 -0.50 0.00 -0.75 0.00 0.25 -0.50 0.00 0.00 0.00 -0.25 1.25 0.25 0.00 -0.25 0.00 -0.50 -0.50 0.00 -0.25 0.00 3.33 3.33\n-0.25 0.00 -0.75 -0.50 0.00 -0.75 -0.50 0.00 -0.75 0.00 0.50 -0.50 -0.25 0.00 0.00 -0.50 0.25 1.25 -0.25 -0.25 0.00 -0.75 -0.75 0.00 -0.50 0.00 3.33 3.33\n-1.17 0.00 -2.00 -0.50 0.33 -1.00 -1.33 4.00 -2.00 0.00 -0.33 -1.83 -1.00 0.50 0.00 -1.17 0.83 0.17 -0.50 -1.17 0.00 -1.83 -1.33 0.00 0.83 0.00 3.33 3.33\n-0.17 0.00 -0.67 -2.00 -1.50 -0.50 -2.17 -2.00 2.17 0.00 -1.50 0.83 0.67 -2.00 0.00 -1.50 -1.50 -2.00 -1.33 -0.17 0.00 2.50 -2.00 0.00 -0.67 0.00 3.33 3.33\n0.25 0.00 -0.25 0.00 0.00 -0.50 0.00 -0.25 -0.50 0.00 0.00 -0.50 -0.25 0.25 0.00 -0.25 0.00 -0.25 1.00 0.25 0.00 -0.50 -0.75 0.00 -0.50 0.00 3.33 3.33\n-0.50 0.00 -0.50 -0.75 -0.75 1.50 -0.75 -0.25 0.00 0.00 -0.75 0.00 0.00 -0.75 0.00 -1.00 -0.75 -0.75 -0.50 -0.50 0.00 -0.25 0.25 0.00 0.75 0.00 3.33 3.33\n0.00 0.00 -0.25 -0.75 -0.50 -0.25 -0.75 -0.75 0.75 0.00 -0.50 0.25 0.25 -0.75 0.00 -0.50 -0.50 -0.75 -0.50 0.00 0.00 1.00 -0.75 0.00 -0.25 0.00 3.33 3.33\n-0.67 0.00 -2.00 -1.17 0.17 -2.00 -1.33 -0.17 -2.00 0.00 1.83 -1.33 -0.67 0.00 0.00 -1.17 0.67 2.83 -0.50 -0.67 0.00 -1.83 -2.00 0.00 -1.33 0.00 3.33 3.33\n0.25 0.00 -0.25 0.00 0.00 -0.50 0.00 -0.25 -0.50 0.00 0.00 -0.50 -0.25 0.25 0.00 -0.25 0.00 -0.25 1.00 0.25 0.00 -0.50 -0.75 0.00 -0.50 0.00 3.33 3.33\n-0.50 0.00 -0.75 -0.25 0.00 -0.25 -0.50 2.00 -0.75 0.00 -0.25 -0.75 -0.50 0.25 0.00 -0.50 0.00 0.00 -0.25 -0.50 0.00 -0.75 -0.50 0.00 0.50 0.00 3.33 3.33\n-0.50 0.00 -0.50 -0.75 -0.75 1.50 -0.75 -0.25 0.00 0.00 -0.75 0.00 0.00 -0.75 0.00 -1.00 -0.75 -0.75 -0.50 -0.50 0.00 -0.25 0.25 0.00 0.75 0.00 3.33 3.33\n0.17 0.00 -0.67 -0.50 -0.50 -1.33 -1.00 -1.17 -0.83 0.00 -0.50 -0.83 -0.67 0.17 0.00 -0.67 -0.50 -0.67 1.17 2.67 0.00 -0.33 -1.50 0.00 -1.33 0.00 3.33 3.33\n-0.25 0.00 -0.75 -0.50 0.00 -0.75 -0.50 0.00 -0.75 0.00 0.50 -0.50 -0.25 0.00 0.00 -0.50 0.25 1.25 -0.25 -0.25 0.00 -0.75 -0.75 0.00 -0.50 0.00 3.33 3.33\n-0.67 0.00 -2.00 -0.50 0.83 -2.00 -1.33 -0.50 -2.00 0.00 2.67 -1.33 -0.50 0.00 0.00 -0.67 1.33 1.17 0.00 -0.67 0.00 -1.33 -1.83 0.00 -1.17 0.00 3.33 3.33\n",
    "sequences": ">query\nGGMKTAYIAKQRQISFVKSHFSRQLL\n>other\nAAMKSAYLAKQRQISFVRSHFSRKAA\n"
  }
}
```

**Response:**
```json
{
  "text": "########################################\n# Program: prophet\n# Rundate: X\n# Commandline: prophet\n#    -auto\n#    -infile profile.dat\n#    -sequence sequences.dat\n#    -outfile out.txt\n# Align_format: simple\n# Report_file: out.txt\n########################################\n\n#=======================================\n#\n# Aligned_sequences: 2\n# 1: demo\n# 2: query\n# Matrix: EBLOSUM62\n#\n# Length: 22\n# Identity:      22/22 (100.0%)\n# Similarity:    22/22 (100.0%)\n# Gaps:           0/22 ( 0.0%)\n# Score: 30.5\n# \n#\n#=======================================\n\ndemo               1 MKTAYIAKQRQISFVKSHFSRQ     22\n                     ||||||||||||||||||||||\nquery              3 MKTAYIAKQRQISFVKSHFSRQ     24\n\n\n#=======================================\n#\n# Aligned_sequences: 2\n# 1: demo\n# 2: other\n# Matrix: EBLOSUM62\n#\n# Length: 22\n# Identity:      18/22 (81.8%)\n# Similarity:    22/22 (100.0%)\n# Gaps:           0/22 ( 0.0%)\n# Score: 34.34\n# \n#\n#=======================================\n\ndemo               1 MKTAYIAKQRQISFVKSHFSRQ     22\n                     ||:||:|||||||||:|||||:\nother              3 MKSAYLAKQRQISFVRSHFSRK     24\n\n\n#---------------------------------------\n#---------------------------------------\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
