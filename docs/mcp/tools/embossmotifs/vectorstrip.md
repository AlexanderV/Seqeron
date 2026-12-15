# vectorstrip

EMBOSS 6.6.0 vectorstrip: strips the sequence of cloning vector at its 5-prime and 3-prime end, given a vectors file or two linker sequences; the hits are listed and the clipped sequences written.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossMotifs |
| **Tool Name** | `vectorstrip` |
| **Method ID** | `Seqeron.Genomics.Emboss.Motifs.EmbossMotifProgramRunner.Run("vectorstrip")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 vectorstrip: the cloning vectors removed from the ends of nucleotide sequences. Every sequence is searched for the 5' and the 3' sequence of every vector (the lines 'name five three' of the vectors text, or the one vector of alinker and blinker) with the pattern library (the notations of fuzznuc: IUPAC codes, [..], {..}, ?, (n,m), < and >); the mismatches allowed are mismatch percent of the length of the vector sequence, with bestHits the smallest number that gives a hit. The report out.txt lists the matches and the parts of the sequence that are kept, those are the sequences name_from_N_to_M of the file vs.out (sequence format outputFormat; allSequences: the sequences without a match too). Equals the installed program on 420 runs (vectors files with comments, lines that end in .., blanks and tabs, patterns of every type of the library, the options and the messages of the library; standard output, error stream, exit status and written files byte for byte). B09 WP112, F443.

## Core Documentation Reference

- Source: [EmbossMotifPrograms.Vectorstrip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Motifs/EmbossMotifPrograms.Vectorstrip.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | The text of the sequence file (any input format of seqret), or a sequence as letters. |
| `vectors` | string | No | The text of the vectors file: one vector per line, name and the 5' and the 3' sequence separated by blanks or tabs (lines that start with # or end in .. are comments). Without it the vector is alinker and blinker. |
| `alinker` | string | No | The 5' sequence of the vector when there is no vectors text (-alinker). |
| `blinker` | string | No | The 3' sequence of the vector when there is no vectors text (-blinker). |
| `mismatch` | integer | No | The maximum percent of mismatches (-mismatch, default 10). |
| `bestHits` | boolean | No | Show only the best hits, the ones with the fewest mismatches (-besthits, default true). (default: true) |
| `allSequences` | boolean | No | Write the sequences without a match to the output too (-allsequences). (default: false) |
| `outputFormat` | string | No | The sequence output format (-osformat, default fasta). |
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

### Example 1: Sequences with a vectors file

**Tool Call:**
```json
{
  "tool": "vectorstrip",
  "arguments": {
    "sequence": ">s1 demo clone\nACGTACGTTTCCCCAAAAGGGGTTTTGATCGATCGG\n>s2 no vector\nCCCCCCCCCCCCCCCCCCCCCC\n",
    "vectors": "vec1 ACGTACGTTT GATCGATCGG\n# a comment\nvec2 TTTGAC\nbad ..\n"
  }
}
```

**Response:**
```json
{
  "text": "\n\nSequence: s1 \t Vector: vec1\n5' sequence matches:\n\tFrom 1 to 10 with 0 mismatches\n3' sequence matches:\n\tFrom 27 to 36 with 0 mismatches\nSequences output to file:\n\tfrom 11 to 26\n\t\tCCCCAAAAGGGGTTTT\n\tsequence trimmed from 5' end:\n\t\tACGTACGTTT\n\tsequence trimmed from 3' end:\n\t\tGATCGATCGG\n\n\nSequence: s1 \t Vector: vec2\tNo match\n\nSequence: s2 \t Vector: vec1\tNo match\n\nSequence: s2 \t Vector: vec2\tNo match\n",
  "files": {
    "vs.out": ">s1_from_11_to_26 demo clone\nCCCCAAAAGGGGTTTT\n"
  },
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
