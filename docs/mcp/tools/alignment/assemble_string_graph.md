# assemble_string_graph

Assemble reads with a string graph (Myers 2005; SGA): containment removal, dovetail overlap graph, Myers transitive edge reduction (fuzz), optional tip and simple-bubble removal, unitig layout with majority-vote consensus; double-stranded by default.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_string_graph` |
| **Method ID** | `SequenceAssembler.AssembleStringGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Assemble reads with a string graph (Myers 2005; SGA): containment removal, dovetail overlap graph, Myers transitive edge reduction (fuzz), optional tip and simple-bubble removal, unitig layout with majority-vote consensus; double-stranded by default. Contained reads are removed first; the overlap graph comes from the same detection as `assemble_olc` (so `minOverlap` / `minIdentity` have the same meaning); transitive edges are removed with Myers' Algorithm 1 as implemented in SGA (`SGTransitiveReductionVisitor`); simple bubbles follow SGA `SGSmoothingVisitor`; unbranched paths are spelled with the majority-vote consensus. A repeat longer than the reads branches the graph and ends unitigs instead of being resolved greedily. See [String_Graph_Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L294](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L294)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input sequence reads. |
| `minOverlap` | integer | No | Minimum overlap length to accept (bp). (default: 20) |
| `minIdentity` | number | No | Minimum identity ratio for an overlap (and containment) (0.0-1.0). (default: 0.9) |
| `minContigLength` | integer | No | Minimum contig length to keep (bp). (default: 100) |
| `includeReverseComplement` | boolean | No | Double-stranded reads: both orientations of every read are nodes of the bidirected graph; each contig/reverse-complement pair is reported once. False = single-strand graph. (default: true) |
| `allowIndels` | boolean | No | Gapped overlaps (affine-gap overlap alignment, ABySS alignOverlap scoring 5/-4/-12/-4) and gapped layout consensus. False = ungapped Hamming overlaps. (default: false) |
| `matchScore` | number | No | allowIndels only: score of a compatible column (default 5). |
| `mismatchScore` | number | No | allowIndels only: score of an incompatible column (default -4). |
| `gapOpen` | number | No | allowIndels only: score of the first gap column, <= 0 (default -12). |
| `gapExtend` | number | No | allowIndels only: score of each further gap column, <= 0 (default -4). |
| `fuzz` | integer | No | Fuzz of Myers' transitive reduction (SGA FUZZ = 10), >= 0. (default: 10) |
| `minTipLength` | integer | No | Remove dead-end unitigs shorter than this many bases (SGA assemble -l, SGA default 300); 0 = no tip removal. (default: 0) |
| `tipRounds` | integer | No | Maximum tip-removal rounds (SGA -x). (default: 10) |
| `bubbleRounds` | integer | No | Bubble-removal rounds (SGA -b); 0 = keep every bubble. (default: 3) |
| `maxBubbleDivergence` | number | No | Maximum fraction of differing alignment columns between a removed bubble branch and the kept one (SGA -d). (default: 0.05) |
| `maxBubbleGapDivergence` | number | No | Maximum fraction of gap columns (SGA -g). (default: 0.01) |
| `maxBubbleIndelLength` | integer | No | Longest indel run of a removable bubble (SGA --max-indel). (default: 20) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `contigs` | array<string> | Unitig contigs (each contig/reverse-complement pair once). |
| `totalReads` | integer | Number of input reads. |
| `assembledReads` | integer | Reads placed (as layout members or contained reads) in a reported contig. |
| `n50` | number | N50 contig length. |
| `longestContig` | integer | Longest contig length (bp). |
| `totalLength` | integer | Total assembled length (bp). |
| `containedReads` | integer | Reads removed as contained in another read. |
| `overlapEdges` | integer | Dovetail edges of the oriented overlap graph (a twin pair counts twice). |
| `edgesAfterReduction` | integer | Edges left after Myers' transitive reduction. |
| `tipReads` | integer | Reads removed with short dead-end unitigs. |
| `bubbles` | integer | Bubbles collapsed. |
| `bubbleReads` | integer | Reads removed with collapsed bubble branches. |
| `unitigs` | integer | Unbranched paths laid out. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Assembly failed |
| 4002 | The overlap scoring options apply only with allowIndels = true; a score is not finite, or gapOpen / gapExtend > 0 |

## Examples

### Example 1: Opposite-strand reads

**Tool Call:**
```json
{
  "tool": "assemble_string_graph",
  "arguments": {
    "reads": [
      "ATGGCGTGCA",
      "TCGGAACTTGCA"
    ],
    "minOverlap": 4,
    "minIdentity": 1.0,
    "minContigLength": 1
  }
}
```

**Response:**
```json
{
  "contigs": [
    "ATGGCGTGCAAGTTCCGA"
  ],
  "totalReads": 2,
  "assembledReads": 2,
  "n50": 18,
  "longestContig": 18,
  "totalLength": 18,
  "containedReads": 0,
  "overlapEdges": 2,
  "edgesAfterReduction": 2,
  "tipReads": 0,
  "bubbles": 0,
  "bubbleReads": 0,
  "unitigs": 1
}
```

## Worked Example

`TCGGAACTTGCA` is the reverse complement of bases 6-17 of `ATGGCGTGCAAGTTCCGA`; with the default double-stranded model its reverse complement shares the 4-mer `TGCA` suffix/prefix with `ATGGCGTGCA` (minOverlap 4), so both reads lie on one unbranched path and spell the 18-bp contig.

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L294](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L294)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
