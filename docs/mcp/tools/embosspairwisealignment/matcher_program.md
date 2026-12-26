# matcher_program

EMBOSS 6.6.0 matcher as the program runs it: the best N non-intersecting local alignments with the program's integer penalties, sequence qualifiers and the formatted EMBOSS report.

## Overview

| Property | Value |
|----------|-------|
| **Server** | EmbossPairwiseAlignment |
| **Tool Name** | `matcher_program` |
| **Method ID** | `Seqeron.Genomics.Emboss.PairwiseAlignment.EmbossPairwisePrograms.MatcherProgram` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 matcher as the PROGRAM runs it (EmbossPairwisePrograms.MatcherProgram): the best 'alternatives' non-intersecting local alignments of two sequences (Huang-Miller SIM, ties in the order of the program), read as EMBOSS reads sequences (only letters and '*' are kept) and with the sequence qualifiers -sbegin / -send / -sreverse / ... of each input (sequenceQualifiers). The penalties are INTEGERS as in matcher.acd (-gapopen default 16 nucleotide / 14 protein, -gapextend default 4, -alternatives default 1, minima 0 / 0 / 1): a non-integer value is refused ('Invalid integer value'), a value below the minimum is reset to it and the program's warning is returned in standardError; a gap of length k costs gapOpen + (k-1)*gapExtend, also when gapOpen is below gapExtend. Fewer than 'alternatives' alignments is a program abort (InvalidOperationException). Default matrix EDNAFULL (both nucleotide) or EBLOSUM62. Unlike matcher_align (the generic Waterman-Eggert top-N list with free scoring) this tool returns the program result: the items with names, rows, offsets and score, the error text, the program's standard error and, with format, all alignments written by the EMBOSS alignment writer of that name (default pair). VERIFICATION: the program core is the one verified against matcher 6.6.0 (see matcher_align and the A6-3 measurements); this tool adds no computation.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.EmbossQualifierPrograms.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.PairwiseAlignment/EmbossPairwisePrograms.EmbossQualifierPrograms.cs)
- Algorithm doc: [Pairwise_Output_Formats_And_EMBOSS_Programs.md](../../../algorithms/Alignment/Pairwise_Output_Formats_And_EMBOSS_Programs.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence1` | string | Yes | First sequence (-asequence), at least one residue. |
| `sequence2` | string | Yes | Second sequence (-bsequence), at least one residue. |
| `matrix` | string | No | Optional EMBOSS data matrix (-datafile): EBLOSUM62, EPAM250, EDNAFULL, ... or the NCBI name. Omit for EDNAFULL (nucleotide) / EBLOSUM62 (protein). |
| `gapOpen` | number | No | Gap opening penalty (-gapopen, INTEGER, minimum 0; below it: reset with a warning): the cost of a gap of length 1. Omit for 16 (nucleotide) / 14 (protein). |
| `gapExtend` | number | No | Gap extension penalty (-gapextend, INTEGER, minimum 0): the cost of each further gap position. (default: 4) |
| `alternatives` | integer | No | Number of alignments (-alternatives, INTEGER, minimum 1): the best N non-intersecting local alignments; fewer existing is a program abort. (default: 1) |
| `format` | string | No | Optional output format; the alignment written in that format is returned in the result field 'formatted'. Biopython Bio.Align names: fasta, a2m, clustal, phylip, nexus, stockholm (byte for byte as Bio.Align.write; 'emboss:' + name selects the EMBOSS writer of the same name). EMBOSS -aformat names: pair, simple, srspair, srs, markx0, markx1, markx2, markx3, markx10, match, score, sam, tcoffee (two rows) and msf, mega, meganon, nexusnon, paup, paupnon, phylipnon, selex, treecon (any number of rows; EMBOSS prints the run date: now, UTC). Omit for no formatted text. |
| `names` | array<string> | No | Optional names of the rows for the formatted output (default seq1, seq2, ...). |
| `sequenceQualifiers` | string | No | EMBOSS sequence-input qualifiers as on the command line, with the input number: -sbegin1 3 -send1 -2 -sreverse1 -slower1 -supper1 -scircular1 -snucleotide1 -sprotein1 and the same with 2 for the second sequence (begin / end: 1-based, negative = from the end; -sreverse: reverse-complement a nucleotide sequence, the range then refers to the original; -snucleotide / -sprotein force the type). Measured on EMBOSS 6.6.0: the alignment covers the range, and the formatted alignment (default format 'pair') reports the positions of the ORIGINAL sequence, counting down for a reversed one. Omit for the whole sequences. The text is resolved exactly as the EMBOSS program resolves it on its command line after the sequence arguments (ACD, 6.6.0): -sbegin1 3, -sbegin1=3, -nosreverse1, -sreverse1 N, any case, -/--/ prefix, and every UNIQUE abbreviation (-sbeg1, -sre2; uniqueness is decided among all qualifiers of the program, an ambiguous or unknown one is refused). The number is the sequence (1, and 2 for the second sequence of a two-sequence program; 1 for a program with one sequence). An unnumbered qualifier belongs to the LAST sequence given (-sbegin 3 is -sbegin2 3 in a two-sequence program) until a qualifier of another sequence ends that tie; after that it applies to all sequences. -sformat selects the file format of the text; -ufo -fformat -fopenfile name the feature file of a program that takes the features of its sequences (diffseq: the files are given by the tool); -sask -squick -sdbname -sid -iquery are accepted without effect (residue strings have no file); any other qualifier or a stray word is refused. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `alignments` | array of object | The alignments in the program order: name1, name2, alignedSequence1, alignedSequence2, offset1, offset2, offend1, offend2 (residues before / after the aligned part), score. |
| `count` | integer | Number of alignments. |
| `errorText` | string | The error-file text (matcher writes none; empty). |
| `formatted` | string | All alignments written by the EMBOSS alignment writer of the requested format; null without format. |
| `standardError` | string | The program's standard error: the warning 'integer value out of range' of a penalty or -alternatives below its minimum (reset to it); empty otherwise. |

## Errors

| Code | Message |
|------|---------|
| 1001 | a sequence is null, empty or has no letter after reading |
| 1002 | gapOpen / gapExtend / alternatives is not an integer (Invalid integer value) or exceeds the 32-bit score range; unknown matrix; unknown format; malformed sequenceQualifiers |
| 1003 | fewer alignments than alternatives exist (the program aborts; InvalidOperationException) |

## Examples

### Example 1: Two best local alignments (matcher -alternatives 2 -gapopen 8 -gapextend 2)

**Tool Call:**
```json
{
  "tool": "matcher_program",
  "arguments": {
    "sequence1": "GCTCTAAATTTTGTAGCTCTAATT",
    "sequence2": "TTCGCTCTAAATTTC",
    "gapOpen": 8,
    "gapExtend": 2,
    "alternatives": 2
  }
}
```

**Response:**
```json
{
  "alignments": [
    {
      "name1": "a",
      "name2": "b",
      "alignedSequence1": "GCTCTAAATTT",
      "alignedSequence2": "GCTCTAAATTT",
      "offset1": 0,
      "offset2": 3,
      "offend1": 13,
      "offend2": 1,
      "score": 55
    },
    {
      "name1": "a",
      "name2": "b",
      "alignedSequence1": "TAGCTCTAA-TT",
      "alignedSequence2": "TCGCTCTAAATT",
      "offset1": 13,
      "offset2": 1,
      "offend1": 0,
      "offend2": 2,
      "score": 38
    }
  ],
  "count": 2,
  "errorText": "",
  "standardError": ""
}
```

## See Also

- [matcher_align](matcher_align.md)
- [needle_align](needle_align.md)
- [water_align](water_align.md)
