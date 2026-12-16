# dotpath

EMBOSS 6.6.0 dotpath: the non-overlapping word-match dot plot of two sequences, as the data file of -graph data.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossRepeats |
| **Tool Name** | `dotpath` |
| **Method ID** | `Seqeron.Genomics.Emboss.Repeats.EmbossRepeatProgramRunner.Run("dotpath")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 dotpath: the exact word matches of two sequences (wordSize residues or more) reduced to the minimal set of non-overlapping matches (the longest match first, the parts of the others that lie in its dead zone cut away) and drawn as the lines of a dot plot, with the whole set in red first when overlaps is true; a box with ticks and the names of the sequences unless boxit is false. The picture is the data file of -graph data; the text of the tool result is that file dotpath1.dat. The graph parameter names the device (data by default). Devices: data (default), bedgraph, none, and the plplot devices ps (postscript), cps (colourps), hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek (tek4107t), tekt (tektronics), xterm and x11 (xwindows); the file of a plplot device is returned in the files (a binary file as text of its bytes, latin-1), the terminal devices tek, tekt and xterm write their codes to the text of the result and every page prompt is answered with a line feed, x11 stops with "Can't open display" as the program does without a display; the Hershey font files plxtnd5.fnt and plstnd5.fnt of the plplot library (third-party data, owner decision O-16) must be among files. The ported program is refused (ArgumentException) with the message the program prints when it dies, and on the 20 recorded inputs on which the installed program ends in a segmentation fault (a first sequence shorter than the word size: the program reduces a list it never built). VERIFICATION: standard output, error stream, exit status and the data file equal to the installed dotpath 6.6.0 on 340 recorded runs (198 with exit status 0, 122 refused by the program itself, 20 refused for the signal) of every option (B09 F428). B09 WP110c, F428.

## Core Documentation Reference

- Source: [EmbossRepeatCommandPrograms.Dotpath.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Repeats/EmbossRepeatCommandPrograms.Dotpath.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequenceA` | string | Yes | The first sequence (-asequence, the horizontal axis) as text (any input format of seqret). |
| `sequenceB` | string | Yes | The second sequence (-bsequence, the vertical axis) as text; of the type of the first one. |
| `wordSize` | integer | No | Word size (-wordsize, default 4, at least 2). |
| `overlaps` | boolean | No | Display the overlapping matches (-overlaps, default false) in red as well as the minimal set. (default: false) |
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

### Example 1: Two nucleotide sequences, word size 4

**Tool Call:**
```json
{
  "tool": "dotpath",
  "arguments": {
    "sequenceA": ">a first\nACGTAGGCTAGCTAGGATCGATCGGATCGATTTAGCCATCGAT\n",
    "sequenceB": ">b second\nTTTACGTAGGCTAGCTAGGATCGATCGGATCGATTTAGCGGCC\n",
    "wordSize": 4
  }
}
```

**Response:**
```json
{
  "text": "##Maintitle Dotpath: fasta::asequence.dat:a vs fasta::bsequence.dat:b\n##Subtitle X\n##Graphic\n##Screen x1 -6.450000 y1 -6.450000 x2 64.500000 y2 49.450001\nLine x1 1.000000 y1 4.000000 x2 37.000000 y2 40.000000 colour 0\nRectangle x1 0.000000 y1 0.000000 x2 43.000000 y2 43.000000 colour 0\nText2 x1 21.500000 y1 -3.870000 colour 0 size 0.500000 a\nLine x1 0.000000 y1 0.000000 x2 0.000000 y2 -0.645000 colour 0\nText2 x1 0.000000 y1 -1.290000 colour 0 size 0.500000 0\nLine x1 10.000000 y1 0.000000 x2 10.000000 y2 -0.645000 colour 0\nText2 x1 10.000000 y1 -1.290000 colour 0 size 0.500000 10\nLine x1 20.000000 y1 0.000000 x2 20.000000 y2 -0.645000 colour 0\nText2 x1 20.000000 y1 -1.290000 colour 0 size 0.500000 20\nLine x1 30.000000 y1 0.000000 x2 30.000000 y2 -0.645000 colour 0\nText2 x1 30.000000 y1 -1.290000 colour 0 size 0.500000 30\nLine x1 40.000000 y1 0.000000 x2 40.000000 y2 -0.645000 colour 0\nText2 x1 40.000000 y1 -1.290000 colour 0 size 0.500000 40\nTextline x1 -5.160000 y1 21.500000 x2 -5.160000 y2 43.000000 colour 0 size 0.500000 b\nLine x1 0.000000 y1 0.000000 x2 -0.645000 y2 0.000000 colour 0\nText3 x1 -1.290000 y1 0.000000 colour 0 size 0.500000 0\nLine x1 0.000000 y1 10.000000 x2 -0.645000 y2 10.000000 colour 0\nText3 x1 -1.290000 y1 10.000000 colour 0 size 0.500000 10\nLine x1 0.000000 y1 20.000000 x2 -0.645000 y2 20.000000 colour 0\nText3 x1 -1.290000 y1 20.000000 colour 0 size 0.500000 20\nLine x1 0.000000 y1 30.000000 x2 -0.645000 y2 30.000000 colour 0\nText3 x1 -1.290000 y1 30.000000 colour 0 size 0.500000 30\nLine x1 0.000000 y1 40.000000 x2 -0.645000 y2 40.000000 colour 0\nText3 x1 -1.290000 y1 40.000000 colour 0 size 0.500000 40\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
