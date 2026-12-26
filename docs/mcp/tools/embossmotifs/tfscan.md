# tfscan

EMBOSS 6.6.0 tfscan: scans DNA sequences for transcription factor binding sites (the patterns of a TRANSFAC-derived factor file) and reports the hits.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossMotifs |
| **Tool Name** | `tfscan` |
| **Method ID** | `Seqeron.Genomics.Emboss.Motifs.EmbossMotifProgramRunner.Run("tfscan")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 tfscan: the binding sites of transcription factors in nucleotide sequences. The data file transfac (the text of the parameter transfac: one factor per line, 'name pattern accession factor description') holds the patterns (the notations of fuzznuc: IUPAC codes, [..], {..}, ?, (n,m), < and >; mismatch mismatches allowed); the hits of at least minLength residues are the features of the report out.txt (default format seqtable: start, end, accession, factor, sequence; every report format of EMBOSS, the report qualifiers of reportQualifiers). Equals the installed program on 420 runs (data files with comments, blanks, tabs and damaged lines, patterns of every type of the library, ranges, the report options and the messages of the library; standard output, error stream, exit status and written files byte for byte). B09 WP112, F444.

## Core Documentation Reference

- Source: [EmbossMotifPrograms.Tfscan.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.Tfscan.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The text of the nucleotide sequence file (any input format of seqret), or a sequence as letters. |
| `transfac` | string | Yes | The text of the data file of the transcription factors: a line 'name pattern accession factor description' for every factor (lines that start with # or ! are comments). |
| `reportFormat` | string | No | The report format (-rformat, default seqtable): simple, embl, genbank, gff, gff3, pir, swiss, dasgff, debug, listfile, dbmotif, diffseq, draw, restrict, excel, feattable, motif, nametable, regions, seqtable, srs, summary, table, tagseq. |
| `reportQualifiers` | string | No | Report qualifiers as typed on the command line: -raccshow -rdesshow -rusashow -norscoreshow -norstrandshow -rmaxall N -rmaxseq N (-rformat is the parameter reportFormat). |
| `mismatch` | integer | No | The number of mismatches allowed in a site (-mismatch, default 0). |
| `minLength` | integer | No | Report the sites of at least this length (-minlength, default 1). |
| `sequenceFormat` | string | No | The input format (-sformat1); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `text` | string | The text of the main output of the program (the report file out.txt, or the data file of the graph). |
| `files` | object | The other files the program wrote, by name. |
| `messages` | string[] | What the library printed on the error stream (warnings and errors). |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequence cannot be empty |
| 1002 | The program died: the messages of the library (a value it refuses, an input no reader reads), or an input on which the reference program ends in a signal (refused) |

## Examples

### Example 1: Sequences scanned with a factor file

**Tool Call:**
```json
{
  "tool": "tfscan",
  "arguments": {
    "sequence": ">p1 promoter\nGGATAAGTTTGACTCAGGATAAGCCC\n>p2 none\nCCCCCCCCCCCC\n",
    "transfac": "GATA1 GATAAG ACC1 GATA binding factor 1\n# comment\nAP1 TGACTCA ACC2 AP-1 like\nSP1 GGGCGG ACC3 SP1\nCREB TGACGTCA ACC4 CREB\n"
  }
}
```

**Response:**
```json
{
  "text": "########################################\n# Program: tfscan\n# Rundate: X\n# Commandline: tfscan\n#    -auto\n#    -sequence sequence.dat\n#    -menu C\n#    -custom transfac.dat\n#    -outfile out.txt\n# Report_format: seqtable\n# Report_file: out.txt\n########################################\n\n#=======================================\n#\n# Sequence: p1     from: 1   to: 26\n# HitCount: 3\n#=======================================\n\n  Start     End  Strand Accession Factor                Sequence\n     10      16       + ACC2      AP-1 like             TGACTCA\n     18      23       + ACC1      GATA binding factor 1 GATAAG\n      2       7       + ACC1      GATA binding factor 1 GATAAG\n\n#---------------------------------------\n#---------------------------------------\n\n#---------------------------------------\n# Reported_sequences: 1\n# Reported_hitcount: 3\n#---------------------------------------\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
