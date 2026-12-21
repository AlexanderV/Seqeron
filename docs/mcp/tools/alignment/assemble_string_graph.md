# assemble_string_graph

Assemble reads with a string graph. Default layout 'sga': the real SGA pipeline (sga preprocess -p 0, sga index, sga overlap -m -e, sga assemble 0.10.15: irreducible FM-index overlaps in the real ED order, containment rounds, simplify, tip trimming, small-repeat resolution, bubble smoothing with -variants.fa, vertex hash order, contig-N naming and strand); double-stranded and ungapped; where the real sga overlap exits on a substring read (run sga rmdup) the duplicate / substring reads are removed first and the overlap step runs again; a bubble whose branches tie in coverage (or has three or more branches) follows the creation order of the walks, the real program orders them by heap address. Layout 'compact-unitig' (single-strand graphs, allowIndels, or on request): containment removal, dovetail overlap graph, Myers transitive edge reduction (fuzz), SGA assemble clean-up on the compact graph, unitig layout with majority-vote consensus, duplicate-edge removal (SGDuplicateVisitor), optional SGA FM-index overlap detection and SGGraphStatsVisitor lines.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_string_graph` |
| **Method ID** | `SequenceAssembler.AssembleStringGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Assemble reads with a string graph. Default layout 'sga': the real SGA pipeline (sga preprocess -p 0, sga index, sga overlap -m -e, sga assemble 0.10.15: irreducible FM-index overlaps in the real ED order, containment rounds, simplify, tip trimming, small-repeat resolution, bubble smoothing with -variants.fa, vertex hash order, contig-N naming and strand); double-stranded and ungapped; where the real sga overlap exits on a substring read (run sga rmdup) the duplicate / substring reads are removed first and the overlap step runs again; a bubble whose branches tie in coverage (or has three or more branches) follows the creation order of the walks, the real program orders them by heap address. Layout 'compact-unitig' (single-strand graphs, allowIndels, or on request): containment removal, dovetail overlap graph, Myers transitive edge reduction (fuzz), SGA assemble clean-up on the compact graph, unitig layout with majority-vote consensus, duplicate-edge removal (SGDuplicateVisitor), optional SGA FM-index overlap detection and SGGraphStatsVisitor lines. Contained reads are removed first; the overlap graph comes from the same detection as `assemble_olc` (so `minOverlap` / `minIdentity` have the same meaning); transitive edges are removed with Myers' Algorithm 1 as implemented in SGA (`SGTransitiveReductionVisitor`); bubbles follow SGA `SGSmoothingVisitor` with the `SGSearch` breadth-first walk search (simple and complex bubbles; the indel limit is SGA's cumulative gap length), small repeats `SGSmallRepeatResolveVisitor` (`smallRepeatResolveLength`, SGA `--resolve-small`), and `maxEdges` is SGA `--max-edges`; unbranched paths are spelled with the majority-vote consensus. A repeat longer than the reads branches the graph and ends unitigs instead of being resolved greedily. See [String_Graph_Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L394](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L394)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input sequence reads. |
| `minOverlap` | integer | No | Minimum overlap length to accept (bp). Omitted = 45, SGA `overlap -m` (`DEFAULT_MIN_OVERLAP`, `SGACommon.h:31`); the former 20 stays available explicitly. |
| `minIdentity` | number | No | Minimum identity ratio for an overlap (and containment) (0.0-1.0). Omitted = 1.0 (exact), SGA `overlap -e` default 0 (`overlap.cpp:64`); pass e.g. 0.95 for approximate overlaps (and `allowIndels`). |
| `minContigLength` | integer | No | Minimum contig length to keep (bp). Omitted = 0: `sga assemble` has no minimum contig length. |
| `includeReverseComplement` | boolean | No | Double-stranded reads: both orientations of every read are nodes of the bidirected graph; each contig/reverse-complement pair is reported once. False = single-strand graph. (default: true) |
| `allowIndels` | boolean | No | Gapped overlaps (affine-gap overlap alignment, ABySS alignOverlap scoring 5/-4/-12/-4) and gapped layout consensus. False = ungapped Hamming overlaps. (default: false) |
| `matchScore` | number | No | allowIndels only: score of a compatible column (default 5). |
| `mismatchScore` | number | No | allowIndels only: score of an incompatible column (default -4). |
| `gapOpen` | number | No | allowIndels only: score of the first gap column, <= 0 (default -12). |
| `gapExtend` | number | No | allowIndels only: score of each further gap column, <= 0 (default -4). |
| `fuzz` | integer | No | Fuzz of Myers' transitive reduction (SGA FUZZ = 10), >= 0. (default: 10) (compact-unitig layout only: no sga assemble switch.) |
| `minTipLength` | integer | No | Remove dead-end unitigs shorter than this many bases (SGA assemble -l, SGA default 300); 0 = no tip removal. (default: 300) |
| `tipRounds` | integer | No | Maximum tip-removal rounds (SGA -x). (default: 10) |
| `bubbleRounds` | integer | No | Bubble-removal rounds (SGA -b); 0 = keep every bubble. (default: 3) |
| `maxBubbleDivergence` | number | No | Maximum fraction of differing alignment columns between a removed bubble branch and the kept one (SGA -d). (default: 0.05) |
| `maxBubbleGapDivergence` | number | No | Maximum fraction of gap columns (SGA -g). (default: 0.01) |
| `maxBubbleIndelLength` | integer | No | Longest indel of a removable bubble branch (SGA --max-indel); cumulative gap length unless `cumulativeIndelLength` = false. (default: 20) |
| `cumulativeIndelLength` | boolean | No | true (SGA): the compared indel length is the total number of gap columns of the alignment; false = longest single indel run. (default: true; compact-unitig layout only: no sga assemble switch.) |
| `maxBubbleWalks` | integer | No | Most branches of a bubble (SGA MAX_WALKS). (default: 10; compact-unitig layout only: no sga assemble switch.) |
| `maxBubbleDistance` | integer | No | Longest bubble walk in bases (SGA MAX_DISTANCE). (default: 5000; compact-unitig layout only: no sga assemble switch.) |
| `smallRepeatResolveLength` | integer | No | Small-repeat resolution (SGA -r/--resolve-small=LEN); 0 = off. (default: 0) |
| `maxEdges` | integer | No | Edge cap per read (SGA --max-edges): reads above the cap become super repeats and lose all edges. (default: 128) |
| `overlapMethod` | string | No | Overlap detection: 'suffix-array' (default) or 'fm-index' (SGA's FM-index search over A/C/G/T reads; same edges with identity 1.0; not with allowIndels). (default: suffix-array; compact-unitig layout only, the sga layout always runs sga overlap.) |
| `fmIrreducibleOnly` | boolean | No | overlapMethod = fm-index only: keep only irreducible overlaps like sga overlap. (default: false; compact-unitig layout only, fixed to true with sga.) |
| `fmSeedLength` | integer | No | overlapMethod = fm-index and minIdentity < 1: SGA overlap -l seed length (0 = computed). (default: 0) |
| `fmSeedStride` | integer | No | overlapMethod = fm-index: SGA overlap -s seed stride (0 = the seed length). (default: 0) |
| `fmMaxSeeds` | integer | No | overlapMethod = fm-index and minIdentity < 1: abort a read with more live seeds than this (-1 = never). (default: -1) |
| `removeDuplicateEdges` | boolean | No | SGA SGDuplicateVisitor: keep only the shortest of several edges of a vertex in one direction to the same neighbour vertex. (default: true; compact-unitig layout only: no sga assemble switch.) |
| `layout` | string | No | 'sga' (default for double-stranded ungapped graphs): the real SGA pipeline; 'compact-unitig': the earlier compact-graph unitig route (default when includeReverseComplement is false or allowIndels is true). With sga, fuzz, cumulativeIndelLength, maxBubbleWalks, maxBubbleDistance and removeDuplicateEdges have no sga assemble switch and must keep their defaults; overlapMethod / fmIrreducibleOnly are fixed (sga overlap, irreducible overlaps). |
| `readIds` | array<string> | No | layout = sga only: read identifiers (the vertex hash keys, hence the contig order); default r0, r1, ... by input index. One unique id per read. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `contigs` | array<string> | Contigs: layout sga = in -contigs.fa order on the SGA strand; compact-unitig = unitig contigs (each contig/reverse-complement pair once). |
| `totalReads` | integer | Number of input reads. |
| `assembledReads` | integer | Reads in a reported contig (sga: summed contig coverage = reads merged into contigs; compact-unitig: reads placed as layout members or contained reads). |
| `n50` | number | N50 contig length. |
| `longestContig` | integer | Longest contig length (bp). |
| `totalLength` | integer | Total assembled length (bp). |
| `containedReads` | integer | Reads removed as contained in another read (sga: SGContainRemoveVisitor / SGIdenticalRemoveVisitor; reads dropped by sga preprocess are not counted). |
| `overlapEdges` | integer | Dovetail edges of the oriented overlap graph (a twin pair counts twice). (sga: ED records of sga overlap) |
| `edgesAfterReduction` | integer | Edges left after Myers' transitive reduction. (sga: the same ED records: sga overlap writes irreducible overlaps) |
| `tipReads` | integer | Reads removed with short dead-end unitigs. |
| `bubbles` | integer | Bubbles collapsed. |
| `bubbleReads` | integer | Reads removed with collapsed bubble branches. |
| `unitigs` | integer | Unbranched paths laid out. |
| `complexBubbles` | integer | Of `bubbles`, those with more than two branches. |
| `smallRepeatEdges` | integer | Edges removed by small-repeat resolution. |
| `superRepeatReads` | integer | Reads whose edges were deleted by the edge cap (super repeats). |
| `duplicateEdges` | integer | Edges deleted as duplicates (SGA SGDuplicateVisitor). |
| `inputStats` | string | SGA SGGraphStatsVisitor line of the graph entering the clean-up. |
| `finalStats` | string | SGA SGGraphStatsVisitor line of the final compacted graph. |
| `layout` | string | Layout used: 'sga' or 'compact-unitig'. |
| `contigIds` | array<string> | layout = sga: the contig-N ids of -contigs.fa (same order as contigs); null with compact-unitig. |
| `variantsFasta` | string | layout = sga: text of -variants.fa (kept walk variant-N/0 and removed walks variant-N/i with IGD/ITD/MID/InternalCigar); null with compact-unitig. |

## Errors

| Code | Message |
|------|---------|
| 4001 | Assembly failed |
| 4002 | The overlap scoring options apply only with allowIndels = true; a score is not finite, or gapOpen / gapExtend > 0 |
| 4003 | layout 'sga' with includeReverseComplement = false or allowIndels = true, an unknown layout, or an option without an sga assemble switch (fuzz, cumulativeIndelLength, maxBubbleWalks, maxBubbleDistance, removeDuplicateEdges) with layout sga |

## Examples

### Example 1: Opposite-strand reads (compact-unitig layout)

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
    "minContigLength": 1,
    "layout": "compact-unitig"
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
  "unitigs": 1,
  "complexBubbles": 0,
  "smallRepeatEdges": 0,
  "superRepeatReads": 0
}
```

### Example 2: Seven reads of a 400-base genome, one on the opposite strand (default sga layout; real sga 0.10.15 gives the same contig)

**Tool Call:**
```json
{
  "tool": "assemble_string_graph",
  "arguments": {
    "reads": [
      "AGACTTTCAAAGATATGCTGGGTAGAGGTCGAGGTTATTATTTGTTACCAATTCTCATTGTGTTTCGGAACTTGCGTTTTAGGTATGTCTTAGTGACTCT",
      "GGGAATCACCATTCCTTATTAGGAACGGATCGAGGACTGCCTTGGTATTTAGAGTCACTAAGACATACCTAAAACGCAAGTTCCGAAACACAATGAGAAT",
      "AAATACCAAGGCAGTCCTCGATCCGTTCCTAATAAGGAATGGTGATTCCCTGTCATACCAATCTACCCCCTGTTATGCGCGTTTGTCGTTAGACCAATGT",
      "TGTCATACCAATCTACCCCCTGTTATGCGCGTTTGTCGTTAGACCAATGTCAGCGCAGCGGCAGATCAAGCAGGAGGCGGAATGTAAACAGAAGGTATGC",
      "CAGCGCAGCGGCAGATCAAGCAGGAGGCGGAATGTAAACAGAAGGTATGCTTAGGTGGATAGGGAGTGAGCAACAAACGGATCGTTTCTCCCATGCCAAG",
      "TTAGGTGGATAGGGAGTGAGCAACAAACGGATCGTTTCTCCCATGCCAAGTTGGCACAGGGAACTACCTGCGGCGGTTTGCCTCTAGTACAGGGCAACGA",
      "TTGGCACAGGGAACTACCTGCGGCGGTTTGCCTCTAGTACAGGGCAACGATTCAACTGGGACCGGGGCTCATTGCACGCCAAAGAGGCCCCAGTAATGGA"
    ],
    "minOverlap": 45
  }
}
```

**Response:**
```json
{
  "contigs": [
    "AGACTTTCAAAGATATGCTGGGTAGAGGTCGAGGTTATTATTTGTTACCAATTCTCATTGTGTTTCGGAACTTGCGTTTTAGGTATGTCTTAGTGACTCTAAATACCAAGGCAGTCCTCGATCCGTTCCTAATAAGGAATGGTGATTCCCTGTCATACCAATCTACCCCCTGTTATGCGCGTTTGTCGTTAGACCAATGTCAGCGCAGCGGCAGATCAAGCAGGAGGCGGAATGTAAACAGAAGGTATGCTTAGGTGGATAGGGAGTGAGCAACAAACGGATCGTTTCTCCCATGCCAAGTTGGCACAGGGAACTACCTGCGGCGGTTTGCCTCTAGTACAGGGCAACGATTCAACTGGGACCGGGGCTCATTGCACGCCAAAGAGGCCCCAGTAATGGA"
  ],
  "totalReads": 7,
  "assembledReads": 7,
  "n50": 400,
  "longestContig": 400,
  "totalLength": 400,
  "containedReads": 0,
  "overlapEdges": 6,
  "edgesAfterReduction": 6,
  "tipReads": 0,
  "bubbles": 0,
  "bubbleReads": 0,
  "unitigs": 1,
  "complexBubbles": 0,
  "smallRepeatEdges": 0,
  "superRepeatReads": 0,
  "duplicateEdges": 0,
  "layout": "sga",
  "contigIds": [
    "contig-0"
  ],
  "variantsFasta": ""
}
```

## Worked Example

`TCGGAACTTGCA` is the reverse complement of bases 6-17 of `ATGGCGTGCAAGTTCCGA`; with the default double-stranded model its reverse complement shares the 4-mer `TGCA` suffix/prefix with `ATGGCGTGCA` (minOverlap 4), so both reads lie on one unbranched path and spell the 18-bp contig (compact-unitig layout; the default sga layout would drop both reads, `sga preprocess` discards reads shorter than 40 bases, and returns no contig).

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L394](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L394)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
