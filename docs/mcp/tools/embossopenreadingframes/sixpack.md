# sixpack

EMBOSS 6.6.0 sixpack: a nucleotide sequence displayed with its six frame translations and the open reading frames it contains (the ORFs as protein sequences).

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossOpenReadingFrames |
| **Tool Name** | `sixpack` |
| **Method ID** | `Seqeron.Genomics.Emboss.OpenReadingFrames.EmbossOrfProgramRunner.Run("sixpack")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 sixpack: the report out.txt shows the nucleotide sequence in blocks of width bases with the translations of the three forward frames above it and (reverse, default) the complement and the three reverse frames below it (the sequence numbered or with tick numbers; ranges in upper case, highlight ranges coloured with html), then the number of open reading frames of every frame; the ORFs of at least orfminsize residues (the first and the last one even if shorter or not closed by a stop: firstorf, lastorf; mstart: only ORFs that start with M) are the protein sequences name_ORFn of the file orfs.txt (sequence format outputFormat). Equals the installed program on 400 runs (every input format of seqret, ranges and range files, all display options, the messages of the library; standard output, error stream, exit status and written files byte for byte). B09 WP112, F441.

## Core Documentation Reference

- Source: [EmbossOrfPrograms.Sixpack.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.OpenReadingFrames/EmbossOrfPrograms.Sixpack.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The text of the nucleotide sequence file (any input format of seqret), or a sequence as letters. |
| `table` | string | No | The genetic code (-table): 0 Standard, 1 Standard with alternative initiation codons, 2 Vertebrate Mitochondrial, 3 Yeast Mitochondrial, 4 Mold/Protozoan/Coelenterate Mitochondrial, 5 Invertebrate Mitochondrial, 6 Ciliate Macronuclear, 9 Echinoderm Mitochondrial, 10 Euplotid Nuclear, 11 Bacterial, 12 Alternative Yeast Nuclear, 13 Ascidian Mitochondrial, 14 Flatworm Mitochondrial, 15 Blepharisma Macronuclear, 16 Chlorophycean Mitochondrial, 21 Trematode Mitochondrial, 22 Scenedesmus obliquus, 23 Thraustochytrium Mitochondrial. |
| `firstorf` | boolean | No | Count the beginning of the sequence as a possible ORF even if it is shorter than orfminsize (-firstorf, default true). (default: true) |
| `lastorf` | boolean | No | Count the end of the sequence as a possible ORF even if it is not closed by a stop or is shorter than orfminsize (-lastorf, default true). (default: true) |
| `mstart` | boolean | No | Report only the ORFs that start with an M (-mstart, default false). (default: false) |
| `reverse` | boolean | No | Display the translations of the three reverse frames and the complement (-reverse, default true). (default: true) |
| `orfminsize` | integer | No | The minimum length of an ORF in residues (-orfminsize, default 1). |
| `uppercase` | string | No | Regions to put in upper case (-uppercase), for example 4-57,78-94 or @file (one range per line; the file is one of files). |
| `highlight` | string | No | Regions to colour with html (-highlight), for example 4-57 red 78-94 green, or @file. |
| `number` | boolean | No | Number the sequence at the beginning and the end of each line (-number, default true; false: numbers of the ticks). (default: true) |
| `width` | integer | No | The number of nucleotides on a line (-width, default 60). |
| `length` | integer | No | The page length (-length, default 0: unlimited). |
| `margin` | integer | No | The margin for the numbers (-margin, default 10). |
| `name` | boolean | No | Show the sequence name (-name, default true). (default: true) |
| `description` | boolean | No | Show the description (-description, default true). (default: true) |
| `offset` | integer | No | The number of the first base (-offset, default 1). |
| `html` | boolean | No | Write HTML (-html, default false). (default: false) |
| `outputFormat` | string | No | The sequence output format of the ORFs (-osformat, default fasta). |
| `sequenceFormat` | string | No | The input format (-sformat1); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin1 -send1 -sreverse1, -slower1 -supper1 -snucleotide1 -sprotein1 -scircular1, -sid1 name, -sdbname1 db, -squick1, -iquery1 query, -ioffset1 bytes. |
| `files` | object | No | More files by name (file name -> text) that the program may read (a file named by a USA, @file of ranges). |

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

### Example 1: Two nucleotide sequences, ORFs of at least four residues

**Tool Call:**
```json
{
  "tool": "sixpack",
  "arguments": {
    "sequence": ">seq1 first sequence\nATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAGCATGAAATTTCGCCTAAGGTACCATGGAATTCTAAGCTAGCTAA\n>seq2 second\nGGATCCATGAAAGCTTGGTACGAATTCATGCCCGGGTTTAAACATATGTAGGGATCCAAGCTTCCGG\n",
    "orfminsize": 4
  }
}
```

**Response:**
```json
{
  "text": "seq1\nfirst sequence\n\n\n          M  A  I  V  M  G  R  *  K  G  A  R  *  H  E  I  S  P  K  V     F1\n           W  P  L  *  W  A  A  E  R  V  P  D  S  M  K  F  R  L  R  Y    F2\n            G  H  C  N  G  P  L  K  G  C  P  I  A  *  n  f  a  *  G  T   F3\n        1 ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAGCATGAAATTTCGCCTAAGGTA 60\n          ----:----|----:----|----:----|----:----|----:----|----:----|\n        1 TACCGGTAACATTACCCGGCGACTTTCCCACGGGCTATCGTACTTTAAAGCGGATTCCAT 60\n           X  A  M  T  I  P  R  Q  F  P  A  R  Y  C  S  I  E  G  L  T    F6\n          X  P  W  Q  L  P  G  S  F  P  H  G  I  A  H  F  K  A  *  P     F5\n            H  G  N  Y  H  A  A  S  L  T  G  S  L  M  F  N  R  R  L  Y   F4\n\n\n          P  W  N  S  K  L  A  X                                         F1\n           H  G  I  L  S  *  L  X                                        F2\n            M  E  F  *  a  s  *                                          F3\n       61 CCATGGAATTCTAAGCTAGCTAA 83\n          ----:----|----:----|---\n       61 GGTACCTTAAGATTCGATCGATT 83\n           G  H  F  E  L  S  A  L                                        F6\n          V  M  S  N  *  a  l  *                                         F5\n            W  P  I  R  L  *  S                                          F4\n\n##############################\nMinimum size of ORFs : 4\n\nTotal ORFs in frame 1 :     3\nTotal ORFs in frame 2 :     3\nTotal ORFs in frame 3 :     3\nTotal ORFs in frame 4 :     2\nTotal ORFs in frame 5 :     2\nTotal ORFs in frame 6 :     1\n\nTotal ORFs :    14\n##############################\n\n",
  "files": {
    "orfs.txt": ">seq1_1_ORF1  Translation of seq1 in frame 1, ORF 1, threshold 4, 7aa\nMAIVMGR\n>seq1_1_ORF2  Translation of seq1 in frame 1, ORF 2, threshold 4, 4aa\nKGAR\n>seq1_1_ORF3  Translation of seq1 in frame 1, ORF 3, threshold 4, 15aa\nHEISPKVPWNSKLAX\n>seq1_2_ORF1  Translation of seq1 in frame 2, ORF 1, threshold 4, 3aa\nWPL\n>seq1_2_ORF2  Translation of seq1 in frame 2, ORF 2, threshold 4, 21aa\nWAAERVPDSMKFRLRYHGILS\n>seq1_2_ORF3  Translation of seq1 in frame 2, ORF 3, threshold 4, 2aa\nLX\n>seq1_3_ORF1  Translation of seq1 in frame 3, ORF 1, threshold 4, 13aa\nGHCNGPLKGCPIA\n>seq1_3_ORF2  Translation of seq1 in frame 3, ORF 2, threshold 4, 5aa\nGTMEF\n>seq1_3_ORF3  Translation of seq1 in frame 3, ORF 3, threshold 4, 2aa\nAS\n>seq1_4_ORF1  Translation of seq1 in frame 4, ORF 1, threshold 4, 1aa\nS\n>seq1_4_ORF2  Translation of seq1 in frame 4, ORF 2, threshold 4, 25aa\nLRIPWYLRRNFMLSGTLSAAHYNGH\n>seq1_5_ORF1  Translation of seq1 in frame 5, ORF 1, threshold 4, 5aa\nNSMVP\n>seq1_5_ORF2  Translation of seq1 in frame 5, ORF 2, threshold 4, 18aa\nAKFHAIGHPFSGPLQWPX\n>seq1_6_ORF1  Translation of seq1 in frame 6, ORF 1, threshold 4, 28aa\nLASLEFHGTLGEISCYRAPFQRPITMAX\n"
  },
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
