# dottup

EMBOSS 6.6.0 dottup: the word-match dot plot of two sequences, as the data file of -graph data.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossRepeats |
| **Tool Name** | `dottup` |
| **Method ID** | `Seqeron.Genomics.Emboss.Repeats.EmbossRepeatProgramRunner.Run("dottup")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 dottup: the exact word matches of two sequences (wordSize residues or more) drawn as the diagonal lines of a dot plot, in a box with ticks and the names of the sequences (boxit); stretch draws them on the non-proportional axes of the XY graph instead. The picture is the data file of -graph data (the first line gives the title, the window, then one line per drawing call: Line, Rectangle, Text1 / Text2 / Text3 / Textline with their coordinates, colour and size); the text of the tool result is that file dottup1.dat. The graph parameter names the device (data by default; -xygraph with stretch). Devices: data (default), bedgraph, none, and the plplot devices ps (postscript), cps (colourps), hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek (tek4107t), tekt (tektronics), xterm and x11 (xwindows); the file of a plplot device is returned in the files (a binary file as text of its bytes, latin-1), the terminal devices tek, tekt and xterm write their codes to the text of the result and every page prompt is answered with a line feed, x11 stops with "Can't open display" as the program does without a display; the Hershey font files plxtnd5.fnt and plstnd5.fnt of the plplot library (third-party data, owner decision O-16) must be among files. The ported program is refused (ArgumentException) with the message the program prints when it dies. VERIFICATION: standard output, error stream, exit status and the data file equal to the installed dottup 6.6.0 on 340 recorded runs (195 with exit status 0, 145 refused by the program itself) of every option: word sizes, -stretch, -boxit, sequence ranges and reversal, the graph qualifiers, nucleotide and protein inputs of every format of seqret, sequences up to 10 times longer than the other (B09 F427). B09 WP110c, F427.

## Core Documentation Reference

- Source: [EmbossRepeatCommandPrograms.Dottup.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Repeats/EmbossRepeatCommandPrograms.Dottup.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequenceA` | string | Yes | The first sequence (-asequence, the vertical axis) as text (any input format of seqret). |
| `sequenceB` | string | Yes | The second sequence (-bsequence, the horizontal axis) as text; of the type of the first one. |
| `wordSize` | integer | No | Word size (-wordsize, default 10, at least 2). |
| `stretch` | boolean | No | Use non-proportional axes (-stretch, default false): the XY graph is drawn instead of the dot plot. (default: false) |
| `boxit` | boolean | No | Draw a box around the dot plot (-boxit, default true). (default: true) |
| `formatA` | string | No | The input format of the first sequence (-sformat1); default: the program finds the format. |
| `formatB` | string | No | The input format of the second sequence (-sformat2). |
| `qualifiers` | string | No | Sequence input qualifiers with the number of the sequence (-sbegin1 -send1 -sreverse1 -slower1 ... for the first sequence, -sbegin2 ... for the second). |
| `graphQualifiers` | string | No | Graph qualifiers as typed on the command line: -gtitle T -gsubtitle T -gxtitle T -gytitle T -gdesc T -gdirectory DIR (the picture is written as the data file of -graph data; -goutfile NAME names it NAME1.dat). |
| `graph` | string | No | The graph device (-graph; -xygraph of dottup with stretch): data (default), none or a plplot device (ps, cps, hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek, tekt, xterm, x11; the Hershey font files plxtnd5.fnt and plstnd5.fnt must be among files). |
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

### Example 1: Two nucleotide sequences, word size 5

**Tool Call:**
```json
{
  "tool": "dottup",
  "arguments": {
    "sequenceA": ">a first\nACGTAGGCTAGCTAGGATCGATCGGATCGATTTAGCCATCGAT\n",
    "sequenceB": ">b second\nTTTACGTAGGCTAGCTAGGATCGATCGGATCGATTTAGCGGCC\n",
    "wordSize": 5
  }
}
```

**Response:**
```json
{
  "text": "##Maintitle Dottup: fasta::asequence.dat:a vs fasta::bsequence.dat:b\n##Subtitle X\n##Graphic\n##Screen x1 -5.450000 y1 -5.450000 x2 49.450001 y2 49.450001\nLine x1 4.000000 y1 1.000000 x2 39.000000 y2 36.000000 colour 0\nLine x1 18.000000 y1 24.000000 x2 25.000000 y2 31.000000 colour 0\nLine x1 27.000000 y1 15.000000 x2 34.000000 y2 22.000000 colour 0\nLine x1 20.000000 y1 38.000000 x2 25.000000 y2 43.000000 colour 0\nLine x1 29.000000 y1 38.000000 x2 34.000000 y2 43.000000 colour 0\nLine x1 10.000000 y1 11.000000 x2 14.000000 y2 15.000000 colour 0\nLine x1 14.000000 y1 7.000000 x2 18.000000 y2 11.000000 colour 0\nLine x1 19.000000 y1 20.000000 x2 23.000000 y2 24.000000 colour 0\nLine x1 23.000000 y1 16.000000 x2 27.000000 y2 20.000000 colour 0\nLine x1 23.000000 y1 25.000000 x2 27.000000 y2 29.000000 colour 0\nLine x1 28.000000 y1 20.000000 x2 32.000000 y2 24.000000 colour 0\nRectangle x1 1.000000 y1 1.000000 x2 43.000000 y2 43.000000 colour 0\nText2 x1 22.500000 y1 -2.870000 colour 0 size 0.500000 b\nLine x1 1.000000 y1 1.000000 x2 1.000000 y2 0.355000 colour 0\nText2 x1 1.000000 y1 -0.290000 colour 0 size 0.500000 1\nLine x1 11.000000 y1 1.000000 x2 11.000000 y2 0.355000 colour 0\nText2 x1 11.000000 y1 -0.290000 colour 0 size 0.500000 11\nLine x1 21.000000 y1 1.000000 x2 21.000000 y2 0.355000 colour 0\nText2 x1 21.000000 y1 -0.290000 colour 0 size 0.500000 21\nLine x1 31.000000 y1 1.000000 x2 31.000000 y2 0.355000 colour 0\nText2 x1 31.000000 y1 -0.290000 colour 0 size 0.500000 31\nLine x1 41.000000 y1 1.000000 x2 41.000000 y2 0.355000 colour 0\nText2 x1 41.000000 y1 -0.290000 colour 0 size 0.500000 41\nTextline x1 -4.160000 y1 22.500000 x2 -4.160000 y2 44.000000 colour 0 size 0.500000 a\nLine x1 1.000000 y1 1.000000 x2 0.355000 y2 1.000000 colour 0\nText3 x1 -0.290000 y1 1.000000 colour 0 size 0.500000 1\nLine x1 1.000000 y1 11.000000 x2 0.355000 y2 11.000000 colour 0\nText3 x1 -0.290000 y1 11.000000 colour 0 size 0.500000 11\nLine x1 1.000000 y1 21.000000 x2 0.355000 y2 21.000000 colour 0\nText3 x1 -0.290000 y1 21.000000 colour 0 size 0.500000 21\nLine x1 1.000000 y1 31.000000 x2 0.355000 y2 31.000000 colour 0\nText3 x1 -0.290000 y1 31.000000 colour 0 size 0.500000 31\nLine x1 1.000000 y1 41.000000 x2 0.355000 y2 41.000000 colour 0\nText3 x1 -0.290000 y1 41.000000 colour 0 size 0.500000 41\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
