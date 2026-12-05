# assemble_olc

Assemble reads with the overlap-layout-consensus approach: detect pairwise suffix-prefix overlaps above thresholds, build the overlap graph, greedily lay out contigs, and report N50 / longest / total length.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_olc` |
| **Method ID** | `SequenceAssembler.AssembleOLC` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Assemble reads with the overlap-layout-consensus approach: detect pairwise suffix-prefix overlaps above thresholds, build the overlap graph, greedily lay out contigs, and report N50 / longest / total length.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L214](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L214)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input sequence reads. |
| `minOverlap` | integer | No | Minimum overlap length to accept (bp). (default: 20, a Seqeron convenience equal to the ABySS `MergeContigs` value; the OLC reference, GREEDY / Langmead `greedy_scs`, has no minimum) |
| `minIdentity` | number | No | Minimum identity ratio for an overlap to be accepted (0.0-1.0). (default: 0.9) |
| `kmerSize` | integer | No | K-mer size (unused by OLC path; shared parameter). (default: 31) |
| `minContigLength` | integer | No | Minimum contig length to keep (bp). (default: 100, a Seqeron convenience; no reference value) |
| `includeReverseComplement` | boolean | No | Double-stranded reads (Myers 2005 bidirected overlap graph): both orientations of every read are nodes, an overlap edge is consumed together with its twin, contained reads are detected on either strand, and each contig/reverse-complement pair is reported once (as the ordinally smaller string, case-insensitive). Default false: single-strand GREEDY shortest-common-superstring model (Blum et al. 1994; Langmead `greedy_scs`) in which a read and its reverse complement are unrelated. (default: false) |
| `allowIndels` | boolean | No | Allow insertions/deletions in overlaps: affine-gap suffix/prefix overlap alignments (ABySS `alignOverlap` scoring 5/-4/-12/-4; matches >= `minOverlap` and matches/columns >= `minIdentity`), edges taken by descending matches, consensus of a multiple alignment glued from the pairwise alignments of consecutive reads. False = ungapped Hamming overlaps. (default: false) |
| `matchScore` | number | No | allowIndels only: Score of a compatible column (default 5, ABySS). |
| `mismatchScore` | number | No | allowIndels only: Score of an incompatible column (default -4, ABySS). |
| `gapOpen` | number | No | allowIndels only: Score of the first column of a gap, <= 0 (default -12, ABySS). |
| `gapExtend` | number | No | allowIndels only: Score of each further gap column, <= 0 (default -4, ABySS). |
| `pruneTips` | boolean | No | Opt-in terminal-branch (tip) pruning before the greedy layout (Langmead OLC notes p.26; rule = SGA SGTrimVisitor on the transitively reduced overlap graph, Myers 2005). Default false: the OLC reference (greedy_scs) has no pruning. |
| `minTipLength` | integer | No | pruneTips only: a unit with a dead end shorter than this many bases is removed (SGA assemble -l, default 300). |
| `tipRounds` | integer | No | pruneTips only: maximum tip-removal rounds (SGA assemble -x, default 10). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `contigs` | array<string> | Assembled contig sequences. |
| `totalReads` | integer | Number of input reads. |
| `assembledReads` | integer | Reads placed (as layout members or contained reads) in a reported contig, i.e. one that passes `minContigLength` (Velvet `usedReads`). |
| `n50` | number | N50 contig length. |
| `longestContig` | integer | Longest contig length (bp). |
| `totalLength` | integer | Total assembled length (bp). |

## Errors

| Code | Message |
|------|---------|
| 4001 | Assembly failed |
| 4002 | The overlap scoring options apply only with allowIndels = true; a score is not finite, or gapOpen / gapExtend > 0 |

## Examples

### Example 1: Two overlapping reads

**Tool Call:**
```json
{
  "tool": "assemble_olc",
  "arguments": {
    "reads": [
      "AAAAACCCCC",
      "CCCCCGGGGG"
    ],
    "minOverlap": 5,
    "minIdentity": 0.9,
    "kmerSize": 4,
    "minContigLength": 5
  }
}
```

**Response:**
```json
{
  "contigs": [
    "AAAAACCCCCGGGGG"
  ],
  "totalReads": 2,
  "assembledReads": 2,
  "n50": 15,
  "longestContig": 15,
  "totalLength": 15
}
```

### Example 2: Empty read set

**Tool Call:**
```json
{
  "tool": "assemble_olc",
  "arguments": {
    "reads": [],
    "minOverlap": 5,
    "minIdentity": 0.9,
    "kmerSize": 4,
    "minContigLength": 5
  }
}
```

**Response:**
```json
{
  "contigs": [],
  "totalReads": 0,
  "assembledReads": 0,
  "n50": 0,
  "longestContig": 0,
  "totalLength": 0
}
```

## Worked Example

Reads `AAAAACCCCC` and `CCCCCGGGGG` share a 5-bp `CCCCC` suffix/prefix overlap, so they merge into the single 15-bp contig `AAAAACCCCCGGGGG`.

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L214](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L214)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
