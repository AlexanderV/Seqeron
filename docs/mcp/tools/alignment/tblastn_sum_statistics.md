# tblastn_sum_statistics

Sum statistics of several HSPs of one subject as tblastn -sum_stats true.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `tblastn_sum_statistics` |
| **Method ID** | `AlignmentSignificance.SumStatistics` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The sum statistics of several HSPs of one subject nucleotide sequence as `tblastn -sum_stats true` (the tblastn default) computes them: individual BLOSUM62 Spouge E-values with the subject length divided by 3 a second time and by the gap decay divisor, then the greedy linking of consistent HSPs into sets whose combined E-value is lower (BlastSumStatistics.LinkUnevenGap). blastp has no sum statistics. Each HSP is `queryStart,queryEnd,subjectStart,subjectEnd,score,frame` (0-based, end exclusive, protein coordinates of the translated frame; frame +1..+3 / -1..-3). HSPs whose individual E-value exceeds preLinkEValue come back with setSize 0 and eValue -1.

## Core Documentation Reference

- Source: [AlignmentSignificance.Blast.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/AlignmentSignificance.Blast.cs)
- Algorithm: [Alignment_Significance_Statistics.md](../../../algorithms/Alignment/Alignment_Significance_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `hsps` | array | Yes | HSPs as `queryStart,queryEnd,subjectStart,subjectEnd,score,frame` strings (0-based, end exclusive). |
| `queryLength` | integer | Yes | Query length in residues. |
| `subjectNucleotides` | integer | Yes | Length of the subject nucleotide sequence. |
| `databaseNucleotides` | integer | No | Total nucleotides of the database (default: the subject length). |
| `databaseSequences` | integer | No | Number of subject sequences of the database (default 1). |
| `gapOpen` | integer | No | -gapopen (positive BLAST convention, default 11). (default: 11) |
| `gapExtend` | integer | No | -gapextend (positive BLAST convention, default 1). (default: 1) |
| `preLinkEValue` | number | No | Pre-link E-value filter (default 10). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `hsps` | array | Per input HSP: eValue (the E-value of its set, -1 when dropped) and setSize |
| `linkedSets` | integer | HSPs that belong to a set of more than one HSP |
| `gapOpen` | integer | -gapopen |
| `gapExtend` | integer | -gapextend |

## Errors

| Code | Message |
|------|---------|
| 1001 | An HSP is not queryStart,queryEnd,subjectStart,subjectEnd,score,frame / frame outside +-1..3 |
| 1002 | queryLength / subjectNucleotides / databaseSequences below 1 / gap costs without a BLOSUM62 row |

## Examples

### Example 1: Single HSP

**Input:** `{"hsps": ["0,100,0,100,548,1"], "queryLength": 200, "subjectNucleotides": 684}`

**Response:** setSize 1, E-value = Spouge E-value / 0.9.

## See Also

- [blastp_significance](blastp_significance.md)
- [blast_evalue](blast_evalue.md)
