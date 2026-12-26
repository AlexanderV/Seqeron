# merge_sequences

Merges two overlapping nucleotide or protein sequences like EMBOSS merger: the overlap is found by an end-gaps-free global alignment (substitution matrix picked from sequence1 as merger does, EBLOSUM62 for protein and EDNAFULL for nucleotide, or any EMBOSS -datafile matrix; non-letters are removed as the EMBOSS reader does; gap open penalty 50, gap extend penalty 5, a gap of n columns costs open + (n-1)*extend; overlaps may be suffix/prefix, prefix/suffix or containment and may contain indels), then the merged sequence is walked column by column: agreeing bases are kept, an N takes the other base, a mismatch or gap column takes the base of the sequence with the higher local base-quality window (windows 5, 10, 20; ties keep sequence1), and the longer unaligned flank is copied. Unlike merge_contigs the overlap length is not supplied.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `merge_sequences` |
| **Method ID** | `SequenceAssembler.MergeSequences` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Merges two overlapping nucleotide or protein sequences like EMBOSS merger: the overlap is found by an end-gaps-free global alignment (substitution matrix picked from sequence1 as merger does, EBLOSUM62 for protein and EDNAFULL for nucleotide, or any EMBOSS -datafile matrix; non-letters are removed as the EMBOSS reader does; gap open penalty 50, gap extend penalty 5, a gap of n columns costs open + (n-1)*extend; overlaps may be suffix/prefix, prefix/suffix or containment and may contain indels), then the merged sequence is walked column by column: agreeing bases are kept, an N takes the other base, a mismatch or gap column takes the base of the sequence with the higher local base-quality window (windows 5, 10, 20; ties keep sequence1), and the longer unaligned flank is copied. Unlike merge_contigs the overlap length is not supplied.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L147](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L147)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence1` | string | Yes | First sequence (wins quality ties). |
| `sequence2` | string | Yes | Second sequence. |
| `gapOpen` | number | No | Gap-opening penalty (positive, EMBOSS -gapopen). (default: 50) |
| `gapExtend` | number | No | Gap-extension penalty (positive, EMBOSS -gapextend). (default: 5) |
| `matrix` | string | No | Substitution matrix of the alignment (EMBOSS merger -datafile): EDNAFULL (IUPAC-aware NUC.4.4), EDNAMAT (+5 identical / -4), EDNASIMPLE (+1 / -1), EBLOSUM30-90, EBLOSUM62-12, EBLOSUMN or EPAM10-500; omit = merger's choice (EBLOSUM62 for a protein sequence1, else EDNAFULL). (default: null) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `merged` | string | The merged sequence. |

## Examples

### Example 1: Overlap with a mismatch (EMBOSS merger port)

**Tool Call:**
```json
{
  "tool": "merge_sequences",
  "arguments": {
    "sequence1": "AAAACCCCGGGG",
    "sequence2": "CCCCGTGGTTTT"
  }
}
```

**Response:**
```json
{
  "merged": "AAAACCCCGTGGTTTT"
}
```

### Example 2: Overlap with an insertion (gap open 10, extend 2)

**Tool Call:**
```json
{
  "tool": "merge_sequences",
  "arguments": {
    "sequence1": "TTGACCGATTACAGGTCCAATG",
    "sequence2": "GATTACAGGTTCCAATGAAAC",
    "gapOpen": 10,
    "gapExtend": 2
  }
}
```

**Response:**
```json
{
  "merged": "TTGACCGATTACAGGTTCCAATGAAAC"
}
```

## Errors

| Code | Message |
|------|---------|
| 4001 | gapOpen or gapExtend is negative or not finite |

## Worked Example

Example 1: EDNAFULL alignment CCCCGGGG / CCCCGTGG (score 31); at the mismatch column `G` (sequence1, 3 bases from its end) vs `T` (sequence2, interior) the quality window 5 scores 14/11 vs 18/11, so `T` is used. Example 2: with the cheap gap the alignment `GATTACAGG-TCCAATG` / `GATTACAGGTTCCAATG` (score 70, Biopython ends-free score 70) has a gap column in sequence1; the quality rule (windows 5, 10, 20) is decided in favour of sequence2, whose extra `T` is kept (EMBOSS-port result).

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L147](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.GappedOverlap.cs#L147)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
