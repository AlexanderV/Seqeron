# polydot

EMBOSS 6.6.0 polydot: the all-against-all dot plots of a sequence set in one picture, as the data file of -graph data.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossRepeats |
| **Tool Name** | `polydot` |
| **Method ID** | `Seqeron.Genomics.Emboss.Repeats.EmbossRepeatProgramRunner.Run("polydot")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 polydot: the dot plots of every sequence of a set against every sequence (itself included) in one picture, each plot of the exact word matches of wordSize residues or more in a box (boxit), gap residues apart, with the names of the sequences and the table of the number of lines and points of every sequence; dumpFeatures also writes the matches of every pair as the feature tables of the two sequences (the file features.gff, or in the featureFormat). The picture is the data file of -graph data; the text of the tool result is that file polydot1.dat. The devices that draw with plplot are not ported. The ported program is refused (ArgumentException) with the message the program prints when it dies. VERIFICATION: standard output, error stream, exit status and files equal to the installed polydot 6.6.0 on 340 recorded runs (200 with exit status 0, 140 refused by the program itself) of every option: sets of 1 - 6 nucleotide or protein sequences, word sizes, gap, -boxit, -dumpfeat with every feature output format and file name form, graph qualifiers (B09 F429). B09 WP110c, F429.

## Core Documentation Reference

- Source: [EmbossRepeatCommandPrograms.Polydot.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Repeats/EmbossRepeatCommandPrograms.Polydot.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The sequences of the set as text (any input format of seqret, e.g. FASTA); at least one. |
| `wordSize` | integer | No | Word size (-wordsize, default 6, at least 2). |
| `gap` | integer | No | Gap in residues between the dot plots (-gap, default 10). |
| `boxit` | boolean | No | Draw a box around each dot plot (-boxit, default true). (default: true) |
| `dumpFeatures` | boolean | No | Dump all the matches as feature files (-dumpfeat, default false) into features.gff (or the format of featureFormat). (default: false) |
| `featureFormat` | string | No | The feature output format (-offormat) of dumpFeatures: gff (default), gff3, embl, genbank, swiss, pir, ... |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
| `graphQualifiers` | string | No | Graph qualifiers as typed on the command line: -gtitle T -gsubtitle T -gxtitle T -gytitle T -gdesc T -gdirectory DIR (the picture is written as the data file of -graph data; -goutfile NAME names it NAME1.dat). |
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
| 1001 | The sequences cannot be empty |
| 1002 | The program died: the messages of the library (a value it refuses, an input no reader reads), or an input on which the reference program ends in a signal (refused) |

## Examples

### Example 1: Three sequences, word size 5

**Tool Call:**
```json
{
  "tool": "polydot",
  "arguments": {
    "sequences": ">a first\nACGTAGGCTAGCTAGGATCGATCGGATCGATTTAGCCATCGAT\n>b second\nTTTACGTAGGCTAGCTAGGATCGATCGGATCGATTTAGCGGCC\n>c third\nGGATCGATCGGATCGATTTAGCGGCCACGTAGGCTAGC\n",
    "wordSize": 5,
    "gap": 4
  }
}
```

**Response:**
```json
{
  "text": "##Maintitle Poly dotplot of sequences.dat\n##Subtitle X\n##Graphic\n##Screen x1 -19.800001 y1 -19.800001 x2 204.930008 y2 151.800003\nRectangle x1 0.000000 y1 0.000000 x2 43.000000 y2 43.000000 colour 0\nLine x1 0.000000 y1 0.000000 x2 43.000000 y2 43.000000 colour 0\nLine x1 14.000000 y1 23.000000 x2 22.000000 y2 31.000000 colour 0\nLine x1 23.000000 y1 14.000000 x2 31.000000 y2 22.000000 colour 0\nLine x1 16.000000 y1 37.000000 x2 22.000000 y2 43.000000 colour 0\nLine x1 25.000000 y1 37.000000 x2 31.000000 y2 43.000000 colour 0\nLine x1 37.000000 y1 16.000000 x2 43.000000 y2 22.000000 colour 0\nLine x1 37.000000 y1 25.000000 x2 43.000000 y2 31.000000 colour 0\nLine x1 6.000000 y1 10.000000 x2 11.000000 y2 15.000000 colour 0\nLine x1 10.000000 y1 6.000000 x2 15.000000 y2 11.000000 colour 0\nLine x1 15.000000 y1 19.000000 x2 20.000000 y2 24.000000 colour 0\nLine x1 19.000000 y1 15.000000 x2 24.000000 y2 20.000000 colour 0\nLine x1 19.000000 y1 24.000000 x2 24.000000 y2 29.000000 colour 0\nLine x1 24.000000 y1 19.000000 x2 29.000000 y2 24.000000 colour 0\nLine x1 0.000000 y1 0.000000 x2 0.000000 y2 -1.980000 colour 0\nText2 x1 0.000000 y1 -3.960000 colour 0 size 0.300000 0\nLine x1 10.000000 y1 0.000000 x2 10.000000 y2 -1.980000 colour 0\nText2 x1 10.000000 y1 -3.960000 colour 0 size 0.300000 10\nLine x1 20.000000 y1 0.000000 x2 20.000000 y2 -1.980000 colour 0\nText2 x1 20.000000 y1 -3.960000 colour 0 size 0.300000 20\nLine x1 30.000000 y1 0.000000 x2 30.000000 y2 -1.980000 colour 0\nText2 x1 30.000000 y1 -3.960000 colour 0 size 0.300000 30\nLine x1 40.000000 y1 0.000000 x2 40.000000 y2 -1.980000 colour 0\nText2 x1 40.000000 y1 -3.960000 colour 0 size 0.300000 40\nText2 x1 21.500000 y1 -11.880001 colour 0 size 0.300000 a\nLine x1 0.000000 y1 0.000000 x2 -1.980000 y2 0.000000 colour 0\nText3 x1 -3.960000 y1 0.000000 colour 0 size 0.300000 0\nLine x1 0.000000 y1 10.000000 x2 -1.980000 y2 10.000000 colour 0\nText3 x1 -3.960000 y1 10.000000 colour 0 size 0.300000 10\nLine x1 0.000000 y1 20.000000 x2 -1.980000 y2 20.000000 colour 0\nText3 x1 -3.960000 y1 20.000000 colour 0 size 0.300000 20\nLine x1 0.000000 y1 30.000000 x2 -1.980000 y2 30.000000 colour 0\nText3 x1 -3.960000 y1 30.000000 colour 0 size 0.300000 30\nLine x1 0.000000 y1 40.000000 x2 -1.980000 y2 40.000000 colour 0\nText3 x1 -3.960000 y1 40.000000 colour 0 size 0.300000 40\nTextline x1 -11.880001 y1 21.500000 x2 -11.880001 y2 43.000000 colour 0 size 0.300000 a\nRectangle x1 0.000000 y1 47.000000 x2 43.000000 y2 90.000000 colour 0\nLine x1 0.000000 y1 50.000000 x2 36.000000 y2 86.000000 colour 0\nLine x1 14.000000 y1 73.000000 x2 22.000000 y2 81.000000 colour 0\nLine x1 23.000000 y1 64.000000 x2 31.000000 y2 72.000000 colour 0\nLine x1 37.000000 y1 66.000000 x2 43.000000 y2 72.000000 colour 0\nLine x1 37.000000 y1 75.000000 x2 43.000000 y2 81.000000 colour 0\nLine x1 6.000000 y1 60.000000 x2 11.000000 y2 65.000000 colour 0\nLine x1 10.000000 y1 56.000000 x2 15.000000 y2 61.000000 colour 0\nLine x1 15.000000 y1 69.000000 x2 20.000000 y2 74.000000 colour 0\nLine x1 19.000000 y1 65.000000 x2 24.000000 y2 70.000000 colour 0\nLine x1 19.000000 y1 74.000000 x2 24.000000 y2 79.000000 colour 0\nLine x1 24.000000 y1 69.000000 x2 29.000000 y2 74.000000 colour 0\nLine x1 0.000000 y1 47.000000 x2 -1.980000 y2 47.000000 colour 0\nText3 x1 -3.960000 y1 47.000000 colour 0 size 0.300000 0\nLine x1 0.000000 y1 57.000000 x2 -1.980000 y2 57.000000 colour 0\nText3 x1 -3.960000 y1 57.000000 colour 0 size 0.300000 10\nLine x1 0.000000 y1 67.000000 x2 -1.980000 y2 67.000000 colour 0\nText3 x1 -3.960000 y1 67.000000 colour 0 size 0.300000 20\nLine x1 0.000000 y1 77.000000 x2 -1.980000 y2 77.000000 colour 0\nText3 x1 -3.960000 y1 77.000000 colour 0 size 0.300000 30\nLine x1 0.000000 y1 87.000000 x2 -1.980000 y2 87.000000 colour 0\nText3 x1 -3.960000 y1 87.000000 colour 0 size 0.300000 40\nTextline x1 -11.880001 y1 68.500000 x2 -11.880001 y2 90.000000 colour 0 size 0.300000 b\nRectangle x1 0.000000 y1 94.000000 x2 43.000000 y2 132.000000 colour 0\nLine x1 14.000000 y1 94.000000 x2 36.000000 y2 116.000000 colour 0\nLine x1 0.000000 y1 120.000000 x2 12.000000 y2 132.000000 colour 0\nLine x1 14.000000 y1 103.000000 x2 22.000000 y2 111.000000 colour 0\nLine x1 23.000000 y1 94.000000 x2 31.000000 y2 102.000000 colour 0\nLine x1 37.000000 y1 96.000000 x2 43.000000 y2 102.000000 colour 0\nLine x1 37.000000 y1 105.000000 x2 43.000000 y2 111.000000 colour 0\nLine x1 10.000000 y1 126.000000 x2 15.000000 y2 131.000000 colour 0\nLine x1 15.000000 y1 99.000000 x2 20.000000 y2 104.000000 colour 0\nLine x1 19.000000 y1 95.000000 x2 24.000000 y2 100.000000 colour 0\nLine x1 19.000000 y1 104.000000 x2 24.000000 y2 109.000000 colour 0\nLine x1 24.000000 y1 99.000000 x2 29.000000 y2 104.000000 colour 0\nLine x1 0.000000 y1 94.000000 x2 -1.980000 y2 94.000000 colour 0\nText3 x1 -3.960000 y1 94.000000 colour 0 size 0.300000 0\nLine x1 0.000000 y1 104.000000 x2 -1.980000 y2 104.000000 colour 0\nText3 x1 -3.960000 y1 104.000000 colour 0 size 0.300000 10\nLine x1 0.000000 y1 114.000000 x2 -1.980000 y2 114.000000 colour 0\nText3 x1 -3.960000 y1 114.000000 colour 0 size 0.300000 20\nLine x1 0.000000 y1 124.000000 x2 -1.980000 y2 124.000000 colour 0\nText3 x1 -3.960000 y1 124.000000 colour 0 size 0.300000 30\nTextline x1 -11.880001 y1 113.000000 x2 -11.880001 y2 132.000000 colour 0 size 0.300000 c\nRectangle x1 47.000000 y1 0.000000 x2 90.000000 y2 43.000000 colour 0\nLine x1 50.000000 y1 0.000000 x2 86.000000 y2 36.000000 colour 0\nLine x1 64.000000 y1 23.000000 x2 72.000000 y2 31.000000 colour 0\nLine x1 73.000000 y1 14.000000 x2 81.000000 y2 22.000000 colour 0\nLine x1 66.000000 y1 37.000000 x2 72.000000 y2 43.000000 colour 0\nLine x1 75.000000 y1 37.000000 x2 81.000000 y2 43.000000 colour 0\nLine x1 56.000000 y1 10.000000 x2 61.000000 y2 15.000000 colour 0\nLine x1 60.000000 y1 6.000000 x2 65.000000 y2 11.000000 colour 0\nLine x1 65.000000 y1 19.000000 x2 70.000000 y2 24.000000 colour 0\nLine x1 69.000000 y1 15.000000 x2 74.000000 y2 20.000000 colour 0\nLine x1 69.000000 y1 24.000000 x2 74.000000 y2 29.000000 colour 0\nLine x1 74.000000 y1 19.000000 x2 79.000000 y2 24.000000 colour 0\nLine x1 47.000000 y1 0.000000 x2 47.000000 y2 -1.980000 colour 0\nText2 x1 47.000000 y1 -3.960000 colour 0 size 0.300000 0\nLine x1 57.000000 y1 0.000000 x2 57.000000 y2 -1.980000 colour 0\nText2 x1 57.000000 y1 -3.960000 colour 0 size 0.300000 10\nLine x1 67.000000 y1 0.000000 x2 67.000000 y2 -1.980000 colour 0\nText2 x1 67.000000 y1 -3.960000 colour 0 size 0.300000 20\nLine x1 77.000000 y1 0.000000 x2 77.000000 y2 -1.980000 colour 0\nText2 x1 77.000000 y1 -3.960000 colour 0 size 0.300000 30\nLine x1 87.000000 y1 0.000000 x2 87.000000 y2 -1.980000 colour 0\nText2 x1 87.000000 y1 -3.960000 colour 0 size 0.300000 40\nText2 x1 68.500000 y1 -11.880001 colour 0 size 0.300000 b\nRectangle x1 47.000000 y1 47.000000 x2 90.000000 y2 90.000000 colour 0\nLine x1 47.000000 y1 47.000000 x2 90.000000 y2 90.000000 colour 0\nLine x1 64.000000 y1 73.000000 x2 72.000000 y2 81.000000 colour 0\nLine x1 73.000000 y1 64.000000 x2 81.000000 y2 72.000000 colour 0\nLine x1 56.000000 y1 60.000000 x2 61.000000 y2 65.000000 colour 0\nLine x1 60.000000 y1 56.000000 x2 65.000000 y2 61.000000 colour 0\nLine x1 65.000000 y1 69.000000 x2 70.000000 y2 74.000000 colour 0\nLine x1 69.000000 y1 65.000000 x2 74.000000 y2 70.000000 colour 0\nLine x1 69.000000 y1 74.000000 x2 74.000000 y2 79.000000 colour 0\nLine x1 74.000000 y1 69.000000 x2 79.000000 y2 74.000000 colour 0\nRectangle x1 47.000000 y1 94.000000 x2 90.000000 y2 132.000000 colour 0\nLine x1 64.000000 y1 94.000000 x2 90.000000 y2 120.000000 colour 0\nLine x1 50.000000 y1 120.000000 x2 62.000000 y2 132.000000 colour 0\nLine x1 64.000000 y1 103.000000 x2 72.000000 y2 111.000000 colour 0\nLine x1 73.000000 y1 94.000000 x2 81.000000 y2 102.000000 colour 0\nLine x1 60.000000 y1 126.000000 x2 65.000000 y2 131.000000 colour 0\nLine x1 65.000000 y1 99.000000 x2 70.000000 y2 104.000000 colour 0\nLine x1 69.000000 y1 95.000000 x2 74.000000 y2 100.000000 colour 0\nLine x1 69.000000 y1 104.000000 x2 74.000000 y2 109.000000 colour 0\nLine x1 74.000000 y1 99.000000 x2 79.000000 y2 104.000000 colour 0\nRectangle x1 94.000000 y1 0.000000 x2 132.000000 y2 43.000000 colour 0\nLine x1 94.000000 y1 14.000000 x2 116.000000 y2 36.000000 colour 0\nLine x1 120.000000 y1 0.000000 x2 132.000000 y2 12.000000 colour 0\nLine x1 94.000000 y1 23.000000 x2 102.000000 y2 31.000000 colour 0\nLine x1 103.000000 y1 14.000000 x2 111.000000 y2 22.000000 colour 0\nLine x1 96.000000 y1 37.000000 x2 102.000000 y2 43.000000 colour 0\nLine x1 105.000000 y1 37.000000 x2 111.000000 y2 43.000000 colour 0\nLine x1 95.000000 y1 19.000000 x2 100.000000 y2 24.000000 colour 0\nLine x1 99.000000 y1 15.000000 x2 104.000000 y2 20.000000 colour 0\nLine x1 99.000000 y1 24.000000 x2 104.000000 y2 29.000000 colour 0\nLine x1 104.000000 y1 19.000000 x2 109.000000 y2 24.000000 colour 0\nLine x1 126.000000 y1 10.000000 x2 131.000000 y2 15.000000 colour 0\nLine x1 94.000000 y1 0.000000 x2 94.000000 y2 -1.980000 colour 0\nText2 x1 94.000000 y1 -3.960000 colour 0 size 0.300000 0\nLine x1 104.000000 y1 0.000000 x2 104.000000 y2 -1.980000 colour 0\nText2 x1 104.000000 y1 -3.960000 colour 0 size 0.300000 10\nLine x1 114.000000 y1 0.000000 x2 114.000000 y2 -1.980000 colour 0\nText2 x1 114.000000 y1 -3.960000 colour 0 size 0.300000 20\nLine x1 124.000000 y1 0.000000 x2 124.000000 y2 -1.980000 colour 0\nText2 x1 124.000000 y1 -3.960000 colour 0 size 0.300000 30\nText2 x1 113.000000 y1 -11.880001 colour 0 size 0.300000 c\nRectangle x1 94.000000 y1 47.000000 x2 132.000000 y2 90.000000 colour 0\nLine x1 94.000000 y1 64.000000 x2 120.000000 y2 90.000000 colour 0\nLine x1 120.000000 y1 50.000000 x2 132.000000 y2 62.000000 colour 0\nLine x1 94.000000 y1 73.000000 x2 102.000000 y2 81.000000 colour 0\nLine x1 103.000000 y1 64.000000 x2 111.000000 y2 72.000000 colour 0\nLine x1 95.000000 y1 69.000000 x2 100.000000 y2 74.000000 colour 0\nLine x1 99.000000 y1 65.000000 x2 104.000000 y2 70.000000 colour 0\nLine x1 99.000000 y1 74.000000 x2 104.000000 y2 79.000000 colour 0\nLine x1 104.000000 y1 69.000000 x2 109.000000 y2 74.000000 colour 0\nLine x1 126.000000 y1 60.000000 x2 131.000000 y2 65.000000 colour 0\nRectangle x1 94.000000 y1 94.000000 x2 132.000000 y2 132.000000 colour 0\nLine x1 94.000000 y1 94.000000 x2 132.000000 y2 132.000000 colour 0\nLine x1 94.000000 y1 103.000000 x2 102.000000 y2 111.000000 colour 0\nLine x1 103.000000 y1 94.000000 x2 111.000000 y2 102.000000 colour 0\nLine x1 95.000000 y1 99.000000 x2 100.000000 y2 104.000000 colour 0\nLine x1 99.000000 y1 95.000000 x2 104.000000 y2 100.000000 colour 0\nLine x1 99.000000 y1 104.000000 x2 104.000000 y2 109.000000 colour 0\nLine x1 104.000000 y1 99.000000 x2 109.000000 y2 104.000000 colour 0\nText1 x1 135.960007 y1 128.039993 colour 0 size 0.300000 No. Length  Lines  Points Sequence\nText1 x1 135.960007 y1 124.080002 colour 0 size 0.300000   1     43    35    294 a\nText1 x1 135.960007 y1 120.119995 colour 0 size 0.300000   2     43    29    262 b\nText1 x1 135.960007 y1 116.159996 colour 0 size 0.300000   3     38    27    240 c\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
