# palindrome

EMBOSS 6.6.0 palindrome: inverted repeats (stems with a gap, mismatches allowed) of nucleotide sequences, listed with the arms and the pairing bars.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossRepeats |
| **Tool Name** | `palindrome` |
| **Method ID** | `Seqeron.Genomics.Emboss.Repeats.EmbossRepeatProgramRunner.Run("palindrome")` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 palindrome: looks for inverted repeats (stems of at least minPalindromeLength pairs, a gap of at most gapLimit between the arms, mismatches allowed inside the stem) in every nucleotide sequence of the input, from every start position and every end position of the window, keeping the stems that are not a subset of one found before (overlap) or merging the stems that overlap on both arms (noOverlap); the stems are listed with the arms and the pairing bars unless longer than maxPalindromeLength. Returns the text of the report file out.txt (and any other file the program wrote). The ported program is refused (ArgumentException) with the message the program prints when it dies. VERIFICATION: standard output, error stream, exit status and files equal to the installed palindrome 6.6.0 on 360 recorded runs of every option (every input format of seqret, ranges, ambiguity codes, all four numeric options with clamped and refused values, overlap and nooverlap). The GenomicAnalyzer.FindPalindromes / RepeatFinder.FindInvertedRepeats parity is stated in B09 F425. B09 WP110c, F425.

## Core Documentation Reference

- Source: [EmbossRepeatCommandPrograms.Palindrome.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.Repeats/EmbossRepeatCommandPrograms.Palindrome.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The nucleotide sequence(s) as text (any input format of seqret, e.g. FASTA). |
| `minPalindromeLength` | integer | No | Minimum length of the palindrome stem (-minpallen, default 10; clamped to 1 .. half the sequence). |
| `maxPalindromeLength` | integer | No | Maximum length of the palindrome stem (-maxpallen, default 100; clamped to minPalindromeLength .. half the sequence). |
| `gapLimit` | integer | No | Maximum gap between the arms (-gaplimit, default 100; clamped to 0 .. the sequence length). |
| `mismatches` | integer | No | Number of mismatches allowed in the stem (-nummismatches, default 0). |
| `overlap` | boolean | No | Report the stems that overlap (-overlap, default true); false merges the stems that overlap on both arms (-nooverlap). (default: true) |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper -snucleotide -sprotein -scircular, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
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

### Example 1: Two sequences with a hairpin each

**Tool Call:**
```json
{
  "tool": "palindrome",
  "arguments": {
    "sequences": ">hp1 hairpin\nGGATCATGCGCTAGCTAGGTTTTCCCCTAGCTAGCGCATACGTTAGC\n>hp2 second\nTTGACCATGATGCGCTAGCTAGGAAAACCTAGCTAGCGCATGGATCCATTGA\n",
    "minPalindromeLength": 8
  }
}
```

**Response:**
```json
{
  "text": "Palindromes of:  hp1 \nSequence length is: 47 \nStart at position: 1\nEnd at position: 47\nMinimum length of Palindromes is: 8 \nMaximum length of Palindromes is: 23 \nMaximum gap between elements is: 47 \nNumber of mismatches allowed in Palindrome: 0\n\n\n\nPalindromes:\n6        atgcgctagctagg       19\n         ||||||||||||||\n39       tacgcgatcgatcc       26\n\n\n\n\nPalindromes of:  hp2 \nSequence length is: 52 \nStart at position: 1\nEnd at position: 52\nMinimum length of Palindromes is: 8 \nMaximum length of Palindromes is: 23 \nMaximum gap between elements is: 47 \nNumber of mismatches allowed in Palindrome: 0\n\n\n\nPalindromes:\n10       atgcgctagctagg       23\n         ||||||||||||||\n41       tacgcgatcgatcc       28\n\n\n\n\n",
  "files": {},
  "messages": []
}
```

## See Also

- [Pairwise output formats and EMBOSS programs](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)
