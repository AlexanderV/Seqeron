# prettyplot

EMBOSS 6.6.0 prettyplot: a multiple alignment drawn with boxes, colours and a consensus (the data of the drawing, one file per page).

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `prettyplot` |
| **Method ID** | `Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwiseProgramRunner.Run("prettyplot")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 prettyplot: draws a multiple alignment with the consensus, the boxes round the residues that match it and the colours of the residues (the data of the drawing: -graph data writes one file per page, prettyplot1.dat, prettyplot2.dat ...: Text1 / Text2 / Text3 the names, the residues and the numbers, Line the boxes, Shaded Rectangle the filled boxes, each with its colour number 0 BLACK, 1 RED, 2 YELLOW, 3 GREEN, 4 AQUAMARINE, 5 PINK, 6 WHEAT, 7 GREY, 8 BROWN, 9 BLUE, 10 BLUEVIOLET, 11 CYAN, 12 TURQUOISE, 13 MAGENTA, 14 SALMON, 15 WHITE). The residues of a column are scored against each other with the matrix (matrix: EBLOSUM62 for protein, EDNAFULL for nucleic sets) times the weight of the sequence; the consensus of a column is the residue with the largest matching weight when it reaches ratio times the weight of the set (-plurality), the four collision checks of alternative apply when collision is false; identity requires that many identical residues in the column. Colouring: colourByConsensus (identical to the consensus, similar, other: the colours identityColour, similarColour, otherColour), colourByResidue (the chemical class of the residue) or shade (four of BPLW: black, brown, wheat, white by the score pair); boxes draws the boxes, boxColour fills the box background with boxUse. The result text is the first page (prettyplot1.dat), the other pages and the messages are in files / messages. The null graph device (none) draws nothing; Devices: data (default), bedgraph, none, and the plplot devices ps (postscript), cps (colourps), hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek (tek4107t), tekt (tektronics), xterm and x11 (xwindows); the file of a plplot device is returned in the files (a binary file as text of its bytes, latin-1), the terminal devices tek, tekt and xterm write their codes to the text of the result and every page prompt is answered with a line feed, x11 stops with "Can't open display" as the program does without a display; the Hershey font files plxtnd5.fnt and plstnd5.fnt of the plplot library (third-party data, owner decision O-16) must be among files. Dividing by blocksPerline 0 (residuesPerLine 0) stops the original and is refused. VERIFICATION: standard output, error stream, exit status and written files equal to the installed prettyplot 6.6.0 on 800 recorded runs (every option, matrices, ranges, formats, bad values).

## Core Documentation Reference

- Source: [EmbossPairwisePrograms.Prettyplot.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.Prettyplot.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The text of the alignment (any input format of seqret, e.g. aligned FASTA, Clustal, MSF), or sequences as text; shorter sequences are padded with gaps. |
| `matrix` | string | No | The scoring matrix (-matrixfile): an EMBOSS matrix name (EBLOSUM62 default for protein, EDNAFULL default for nucleic acids, EBLOSUM30 ... EBLOSUM90, EPAM10 ... EPAM500, EDNAMAT, EDNASIMPLE, ENUC.4.4, Epprofile, ENUC.4.2) or the name of a matrix file given in files. |
| `residuesPerLine` | integer | No | Residues on each line (-residuesperline, default 50). |
| `blocksPerLine` | integer | No | Blocks of residues on each line (-blocksperline, 1 to residuesPerLine, default 1). |
| `colourByConsensus` | boolean | No | Colour the residues by their consensus value (-ccolours, default true). |
| `identityColour` | string | No | Colour of the residues identical to the consensus (-cidentity, default RED; BLACK RED YELLOW GREEN AQUAMARINE PINK WHEAT GREY BROWN BLUE BLUEVIOLET CYAN TURQUOISE MAGENTA SALMON WHITE). |
| `similarColour` | string | No | Colour of the residues similar to the consensus (-csimilarity, default GREEN). |
| `otherColour` | string | No | Colour of the other residues (-cother, default BLACK). |
| `colourByResidue` | boolean | No | Colour the residues by their chemical class (-docolour, default false). |
| `shade` | string | No | Shading (-shade): exactly four of B P L W (black, wheat, brown, white; BPLW is the usual shading) or empty; any other value is refused. |
| `pair` | string | No | The three thresholds identical, similar, related (-pair, default 1.5,1.0,0.5); the program checks the count and the minimum 0 only. |
| `identity` | integer | No | Only residues identical in this many sequences of the column count for the consensus (-identity, default 0). |
| `boxes` | boolean | No | Draw the boxes (-doboxes, default true). |
| `boxColour` | boolean | No | Colour the background of the boxes (-boxcol, default false). |
| `boxUse` | string | No | Colour of the background of the boxes (-boxuse, default GREY). |
| `names` | boolean | No | Write the names of the sequences (-name, default true). |
| `maxNameLength` | integer | No | The margin of the names in characters (-maxnamelen, default 10). |
| `numbers` | boolean | No | Write the number of the last residue of each row (-number, default true). |
| `listOptions` | boolean | No | Write the options used on the plot (-listoptions, default true). |
| `ratio` | number | No | The plurality ratio of the consensus (-ratio, 0 to 1, default 0.5). |
| `consensus` | boolean | No | Write the consensus (-consensus, default false). |
| `collision` | boolean | No | Allow collisions in the consensus (-collision, default true). |
| `alternative` | string | No | The collision check used when collisions are not allowed (-alternative): 0 normal, 1, 2 or 3. |
| `portrait` | boolean | No | Portrait page (-portrait, default false). |
| `graph` | string | No | The graph device (-graph): data (default; the files of the pages), none or a plplot device (ps, cps, hpgl, hp7470, hp7580, meta, png, gif, pdf, svg, tek, tekt, xterm, x11; the Hershey font files plxtnd5.fnt and plstnd5.fnt must be among files). |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper, -snucleotide -sprotein, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
| `graphQualifiers` | string | No | Graph qualifiers as typed on the command line: -gtitle T -gsubtitle T -gdesc T -goutfile NAME -gdirectory DIR. |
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

### Example 1: A protein alignment drawn page by page

**Tool Call:**
```json
{
  "tool": "prettyplot",
  "arguments": {
    "sequences": ">seq1 first\nMKTAYIAKQRQISFVKSHFSRQ\n>seq2 second\nMKTAYLAKQRQISFVRSHFSRQ\n>seq3 third\nMKSAYIAKQRQVSFVKSHFSRK\n>seq4 fourth\nMKTAFIAKQRHISFVKSHFTRQ\n",
    "residuesPerLine": 11,
    "listOptions": false,
    "numbers": false,
    "maxNameLength": 5,
    "consensus": true,
    "graphQualifiers": "-gsubtitle SUB"
  }
}
```

**Response:**
```json
{
  "text": "##Maintitle Pretty plot of sequences.dat\n##Subtitle X\n##Graphic\n##Screen x1 -7.000000 y1 0.000000 x2 23.000000 y2 76.000000\nText1 x1 -5.000000 y1 69.000000 colour 0 size 37.647060 seq1\nText1 x1 -5.000000 y1 56.805882 colour 0 size 37.647060 seq2\nLine x1 1.000000 y1 62.902939 x2 1.000000 y2 75.097061 colour 0\nLine x1 1.000000 y1 75.097061 x2 2.000000 y2 75.097061 colour 0\nLine x1 1.000000 y1 50.708824 x2 1.000000 y2 62.902939 colour 0\nLine x1 2.000000 y1 75.097061 x2 3.000000 y2 75.097061 colour 0\nLine x1 3.000000 y1 75.097061 x2 4.000000 y2 75.097061 colour 0\nLine x1 4.000000 y1 75.097061 x2 5.000000 y2 75.097061 colour 0\nLine x1 5.000000 y1 75.097061 x2 6.000000 y2 75.097061 colour 0\nLine x1 6.000000 y1 75.097061 x2 7.000000 y2 75.097061 colour 0\nLine x1 7.000000 y1 75.097061 x2 8.000000 y2 75.097061 colour 0\nLine x1 8.000000 y1 75.097061 x2 9.000000 y2 75.097061 colour 0\nLine x1 9.000000 y1 75.097061 x2 10.000000 y2 75.097061 colour 0\nLine x1 10.000000 y1 75.097061 x2 11.000000 y2 75.097061 colour 0\nLine x1 11.000000 y1 75.097061 x2 12.000000 y2 75.097061 colour 0\nLine x1 12.000000 y1 62.902939 x2 12.000000 y2 75.097061 colour 0\nLine x1 12.000000 y1 50.708824 x2 12.000000 y2 62.902939 colour 0\nText2 x1 1.500000 y1 69.000000 colour 1 size 37.647060 M\nText2 x1 1.500000 y1 56.805882 colour 1 size 37.647060 M\nText2 x1 2.500000 y1 69.000000 colour 1 size 37.647060 K\nText2 x1 2.500000 y1 56.805882 colour 1 size 37.647060 K\nText2 x1 3.500000 y1 69.000000 colour 1 size 37.647060 T\nText2 x1 3.500000 y1 56.805882 colour 1 size 37.647060 T\nText2 x1 4.500000 y1 69.000000 colour 1 size 37.647060 A\nText2 x1 4.500000 y1 56.805882 colour 1 size 37.647060 A\nText2 x1 5.500000 y1 69.000000 colour 1 size 37.647060 Y\nText2 x1 5.500000 y1 56.805882 colour 1 size 37.647060 Y\nText2 x1 6.500000 y1 69.000000 colour 1 size 37.647060 I\nText2 x1 7.500000 y1 69.000000 colour 1 size 37.647060 A\nText2 x1 7.500000 y1 56.805882 colour 1 size 37.647060 A\nText2 x1 8.500000 y1 69.000000 colour 1 size 37.647060 K\nText2 x1 8.500000 y1 56.805882 colour 1 size 37.647060 K\nText2 x1 9.500000 y1 69.000000 colour 1 size 37.647060 Q\nText2 x1 9.500000 y1 56.805882 colour 1 size 37.647060 Q\nText2 x1 10.500000 y1 69.000000 colour 1 size 37.647060 R\nText2 x1 10.500000 y1 56.805882 colour 1 size 37.647060 R\nText2 x1 11.500000 y1 69.000000 colour 1 size 37.647060 Q\nText2 x1 11.500000 y1 56.805882 colour 1 size 37.647060 Q\nText2 x1 6.500000 y1 56.805882 colour 3 size 37.647060 L\n",
  "files": {
    "prettyplot2.dat": "##Graphic\n##Screen x1 -7.000000 y1 0.000000 x2 23.000000 y2 76.000000\nText1 x1 -5.000000 y1 69.000000 colour 0 size 37.647060 seq3\nText1 x1 -5.000000 y1 56.805882 colour 0 size 37.647060 seq4\nText1 x1 -5.000000 y1 32.417645 colour 0 size 37.647060 Conse\nLine x1 1.000000 y1 62.902939 x2 1.000000 y2 75.097061 colour 0\nLine x1 1.000000 y1 50.708824 x2 1.000000 y2 62.902939 colour 0\nLine x1 1.000000 y1 50.708824 x2 2.000000 y2 50.708824 colour 0\nText2 x1 1.500000 y1 32.417645 colour 0 size 37.647060 M\nLine x1 2.000000 y1 50.708824 x2 3.000000 y2 50.708824 colour 0\nText2 x1 2.500000 y1 32.417645 colour 0 size 37.647060 K\nLine x1 3.000000 y1 50.708824 x2 4.000000 y2 50.708824 colour 0\nText2 x1 3.500000 y1 32.417645 colour 0 size 37.647060 T\nLine x1 4.000000 y1 50.708824 x2 5.000000 y2 50.708824 colour 0\nText2 x1 4.500000 y1 32.417645 colour 0 size 37.647060 A\nLine x1 5.000000 y1 50.708824 x2 6.000000 y2 50.708824 colour 0\nText2 x1 5.500000 y1 32.417645 colour 0 size 37.647060 Y\nLine x1 6.000000 y1 50.708824 x2 7.000000 y2 50.708824 colour 0\nText2 x1 6.500000 y1 32.417645 colour 0 size 37.647060 I\nLine x1 7.000000 y1 50.708824 x2 8.000000 y2 50.708824 colour 0\nText2 x1 7.500000 y1 32.417645 colour 0 size 37.647060 A\nLine x1 8.000000 y1 50.708824 x2 9.000000 y2 50.708824 colour 0\nText2 x1 8.500000 y1 32.417645 colour 0 size 37.647060 K\nLine x1 9.000000 y1 50.708824 x2 10.000000 y2 50.708824 colour 0\nText2 x1 9.500000 y1 32.417645 colour 0 size 37.647060 Q\nLine x1 10.000000 y1 50.708824 x2 11.000000 y2 50.708824 colour 0\nText2 x1 10.500000 y1 32.417645 colour 0 size 37.647060 R\nLine x1 12.000000 y1 62.902939 x2 12.000000 y2 75.097061 colour 0\nLine x1 11.000000 y1 50.708824 x2 11.000000 y2 62.902939 colour 0\nLine x1 11.000000 y1 62.902939 x2 12.000000 y2 62.902939 colour 0\nText2 x1 11.500000 y1 32.417645 colour 0 size 37.647060 Q\nText2 x1 11.500000 y1 56.805882 colour 0 size 37.647060 H\nText2 x1 1.500000 y1 69.000000 colour 1 size 37.647060 M\nText2 x1 1.500000 y1 56.805882 colour 1 size 37.647060 M\nText2 x1 2.500000 y1 69.000000 colour 1 size 37.647060 K\nText2 x1 2.500000 y1 56.805882 colour 1 size 37.647060 K\nText2 x1 3.500000 y1 56.805882 colour 1 size 37.647060 T\nText2 x1 4.500000 y1 69.000000 colour 1 size 37.647060 A\nText2 x1 4.500000 y1 56.805882 colour 1 size 37.647060 A\nText2 x1 5.500000 y1 69.000000 colour 1 size 37.647060 Y\nText2 x1 6.500000 y1 69.000000 colour 1 size 37.647060 I\nText2 x1 6.500000 y1 56.805882 colour 1 size 37.647060 I\nText2 x1 7.500000 y1 69.000000 colour 1 size 37.647060 A\nText2 x1 7.500000 y1 56.805882 colour 1 size 37.647060 A\nText2 x1 8.500000 y1 69.000000 colour 1 size 37.647060 K\nText2 x1 8.500000 y1 56.805882 colour 1 size 37.647060 K\nText2 x1 9.500000 y1 69.000000 colour 1 size 37.647060 Q\nText2 x1 9.500000 y1 56.805882 colour 1 size 37.647060 Q\nText2 x1 10.500000 y1 69.000000 colour 1 size 37.647060 R\nText2 x1 10.500000 y1 56.805882 colour 1 size 37.647060 R\nText2 x1 11.500000 y1 69.000000 colour 1 size 37.647060 Q\nText2 x1 3.500000 y1 69.000000 colour 3 size 37.647060 S\nText2 x1 5.500000 y1 56.805882 colour 3 size 37.647060 F\n",
    "prettyplot3.dat": "##Graphic\n##Screen x1 -7.000000 y1 0.000000 x2 23.000000 y2 76.000000\nText1 x1 -5.000000 y1 69.000000 colour 0 size 37.647060 seq1\nText1 x1 -5.000000 y1 56.805882 colour 0 size 37.647060 seq2\nLine x1 1.000000 y1 62.902939 x2 1.000000 y2 75.097061 colour 0\nLine x1 1.000000 y1 75.097061 x2 2.000000 y2 75.097061 colour 0\nLine x1 1.000000 y1 50.708824 x2 1.000000 y2 62.902939 colour 0\nLine x1 2.000000 y1 75.097061 x2 3.000000 y2 75.097061 colour 0\nLine x1 3.000000 y1 75.097061 x2 4.000000 y2 75.097061 colour 0\nLine x1 4.000000 y1 75.097061 x2 5.000000 y2 75.097061 colour 0\nLine x1 5.000000 y1 75.097061 x2 6.000000 y2 75.097061 colour 0\nLine x1 6.000000 y1 75.097061 x2 7.000000 y2 75.097061 colour 0\nLine x1 7.000000 y1 75.097061 x2 8.000000 y2 75.097061 colour 0\nLine x1 8.000000 y1 75.097061 x2 9.000000 y2 75.097061 colour 0\nLine x1 9.000000 y1 75.097061 x2 10.000000 y2 75.097061 colour 0\nLine x1 10.000000 y1 75.097061 x2 11.000000 y2 75.097061 colour 0\nLine x1 11.000000 y1 75.097061 x2 12.000000 y2 75.097061 colour 0\nLine x1 12.000000 y1 62.902939 x2 12.000000 y2 75.097061 colour 0\nLine x1 12.000000 y1 50.708824 x2 12.000000 y2 62.902939 colour 0\nText2 x1 1.500000 y1 69.000000 colour 1 size 37.647060 I\nText2 x1 1.500000 y1 56.805882 colour 1 size 37.647060 I\nText2 x1 2.500000 y1 69.000000 colour 1 size 37.647060 S\nText2 x1 2.500000 y1 56.805882 colour 1 size 37.647060 S\nText2 x1 3.500000 y1 69.000000 colour 1 size 37.647060 F\nText2 x1 3.500000 y1 56.805882 colour 1 size 37.647060 F\nText2 x1 4.500000 y1 69.000000 colour 1 size 37.647060 V\nText2 x1 4.500000 y1 56.805882 colour 1 size 37.647060 V\nText2 x1 5.500000 y1 69.000000 colour 1 size 37.647060 K\nText2 x1 6.500000 y1 69.000000 colour 1 size 37.647060 S\nText2 x1 6.500000 y1 56.805882 colour 1 size 37.647060 S\nText2 x1 7.500000 y1 69.000000 colour 1 size 37.647060 H\nText2 x1 7.500000 y1 56.805882 colour 1 size 37.647060 H\nText2 x1 8.500000 y1 69.000000 colour 1 size 37.647060 F\nText2 x1 8.500000 y1 56.805882 colour 1 size 37.647060 F\nText2 x1 9.500000 y1 69.000000 colour 1 size 37.647060 S\nText2 x1 9.500000 y1 56.805882 colour 1 size 37.647060 S\nText2 x1 10.500000 y1 69.000000 colour 1 size 37.647060 R\nText2 x1 10.500000 y1 56.805882 colour 1 size 37.647060 R\nText2 x1 11.500000 y1 69.000000 colour 1 size 37.647060 Q\nText2 x1 11.500000 y1 56.805882 colour 1 size 37.647060 Q\nText2 x1 5.500000 y1 56.805882 colour 3 size 37.647060 R\n",
    "prettyplot4.dat": "##Graphic\n##Screen x1 -7.000000 y1 0.000000 x2 23.000000 y2 76.000000\nText1 x1 -5.000000 y1 69.000000 colour 0 size 37.647060 seq3\nText1 x1 -5.000000 y1 56.805882 colour 0 size 37.647060 seq4\nText1 x1 -5.000000 y1 32.417645 colour 0 size 37.647060 Conse\nLine x1 1.000000 y1 62.902939 x2 1.000000 y2 75.097061 colour 0\nLine x1 1.000000 y1 50.708824 x2 1.000000 y2 62.902939 colour 0\nLine x1 1.000000 y1 50.708824 x2 2.000000 y2 50.708824 colour 0\nText2 x1 1.500000 y1 32.417645 colour 0 size 37.647060 I\nLine x1 2.000000 y1 50.708824 x2 3.000000 y2 50.708824 colour 0\nText2 x1 2.500000 y1 32.417645 colour 0 size 37.647060 S\nLine x1 3.000000 y1 50.708824 x2 4.000000 y2 50.708824 colour 0\nText2 x1 3.500000 y1 32.417645 colour 0 size 37.647060 F\nLine x1 4.000000 y1 50.708824 x2 5.000000 y2 50.708824 colour 0\nText2 x1 4.500000 y1 32.417645 colour 0 size 37.647060 V\nLine x1 5.000000 y1 50.708824 x2 6.000000 y2 50.708824 colour 0\nText2 x1 5.500000 y1 32.417645 colour 0 size 37.647060 K\nLine x1 6.000000 y1 50.708824 x2 7.000000 y2 50.708824 colour 0\nText2 x1 6.500000 y1 32.417645 colour 0 size 37.647060 S\nLine x1 7.000000 y1 50.708824 x2 8.000000 y2 50.708824 colour 0\nText2 x1 7.500000 y1 32.417645 colour 0 size 37.647060 H\nLine x1 8.000000 y1 50.708824 x2 9.000000 y2 50.708824 colour 0\nText2 x1 8.500000 y1 32.417645 colour 0 size 37.647060 F\nLine x1 9.000000 y1 50.708824 x2 10.000000 y2 50.708824 colour 0\nText2 x1 9.500000 y1 32.417645 colour 0 size 37.647060 S\nLine x1 10.000000 y1 50.708824 x2 11.000000 y2 50.708824 colour 0\nText2 x1 10.500000 y1 32.417645 colour 0 size 37.647060 R\nLine x1 12.000000 y1 62.902939 x2 12.000000 y2 75.097061 colour 0\nLine x1 11.000000 y1 50.708824 x2 12.000000 y2 50.708824 colour 0\nLine x1 12.000000 y1 50.708824 x2 12.000000 y2 62.902939 colour 0\nText2 x1 11.500000 y1 32.417645 colour 0 size 37.647060 Q\nText2 x1 1.500000 y1 56.805882 colour 1 size 37.647060 I\nText2 x1 2.500000 y1 69.000000 colour 1 size 37.647060 S\nText2 x1 2.500000 y1 56.805882 colour 1 size 37.647060 S\nText2 x1 3.500000 y1 69.000000 colour 1 size 37.647060 F\nText2 x1 3.500000 y1 56.805882 colour 1 size 37.647060 F\nText2 x1 4.500000 y1 69.000000 colour 1 size 37.647060 V\nText2 x1 4.500000 y1 56.805882 colour 1 size 37.647060 V\nText2 x1 5.500000 y1 69.000000 colour 1 size 37.647060 K\nText2 x1 5.500000 y1 56.805882 colour 1 size 37.647060 K\nText2 x1 6.500000 y1 69.000000 colour 1 size 37.647060 S\nText2 x1 6.500000 y1 56.805882 colour 1 size 37.647060 S\nText2 x1 7.500000 y1 69.000000 colour 1 size 37.647060 H\nText2 x1 7.500000 y1 56.805882 colour 1 size 37.647060 H\nText2 x1 8.500000 y1 69.000000 colour 1 size 37.647060 F\nText2 x1 8.500000 y1 56.805882 colour 1 size 37.647060 F\nText2 x1 9.500000 y1 69.000000 colour 1 size 37.647060 S\nText2 x1 10.500000 y1 69.000000 colour 1 size 37.647060 R\nText2 x1 10.500000 y1 56.805882 colour 1 size 37.647060 R\nText2 x1 11.500000 y1 56.805882 colour 1 size 37.647060 Q\nText2 x1 1.500000 y1 69.000000 colour 3 size 37.647060 V\nText2 x1 9.500000 y1 56.805882 colour 3 size 37.647060 T\nText2 x1 11.500000 y1 69.000000 colour 3 size 37.647060 K\n"
  },
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
