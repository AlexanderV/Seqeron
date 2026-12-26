# assemble_string_graph

Default layout 'sga' (double-stranded, ungapped): the real SGA pipeline from reads to contigs, byte for byte the output of sga preprocess -p 0, sga index, sga overlap -m (minOverlap) -e (1 - minIdentity) and sga assemble 0.10.15 (-x tipRounds, -l minTipLength, -b bubbleRounds, -d/-g/--max-indel, -r, --max-edges; reads shorter than 40 bases, with an ambiguous base or starting like a Sanger PCR-free primer (primerCheck) are dropped as sga preprocess does; dustFilter = --dust): contigs in -contigs.fa order on the SGA strand with contig-N ids and the -variants.fa text; where the real sga overlap exits on a substring read ("run sga rmdup") the duplicate / substring reads are removed first (sga filter duplicate check) and the overlap step runs again; a bubble whose branches tie in coverage (or with three or more branches) depends on heap-address order in the real program (std::set of search-node pointers) and follows the creation order here. Layout 'compact-unitig' (single-strand graphs, allowIndels, or on request) is the earlier route: Assembles reads with a string graph (Myers 2005; SGA, Simpson & Durbin 2012): removes contained reads, builds the overlap graph of dovetail edges with overhang lengths from the same overlap detection as assemble_olc (ungapped, or affine-gap with allowIndels), removes transitive edges with Myers' Algorithm 1 (fuzz, SGA default 10), removes short dead-end unitigs (tips shorter than minTipLength, SGA default 300; 0 = off) and bubbles (SGA SGSmoothingVisitor with the SGSearch breadth-first walk search: any set of walks from a node that converge on one node, at most maxBubbleWalks of them, each within maxBubbleDistance bases; the best-covered branch is kept when the others are within the divergence / gap-divergence / indel limits; the indel limit is SGA's cumulative gap length unless cumulativeIndelLength = false), optionally resolves small repeats (SGSmallRepeatResolveVisitor, smallRepeatResolveLength > 0, SGA --resolve-small), caps the edges per read (SGA --max-edges 128: reads above the cap become super repeats and lose all edges), and lays out the unbranched paths (unitigs) with the majority-vote consensus. Double-stranded by default (both orientations of every read are nodes; an edge and its twin are removed together; each contig/reverse-complement pair is reported once). Branch nodes (repeats longer than the reads) end unitigs, so no read is placed by guessing. Optionally detects overlaps with SGA's own FM-index search (overlapMethod = fm-index; same edges as the suffix array with identity 1.0 or fmIrreducibleOnly = false, so a performance choice) and removes duplicate edges as SGA's loader does (SGDuplicateVisitor). Reports the contigs, N50 / longest / total length, the sizes of the stages and SGA's graph-statistics lines (input and final graph).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_string_graph` |
| **Method ID** | `SequenceAssembler.AssembleStringGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Default layout 'sga' (double-stranded, ungapped): the real SGA pipeline from reads to contigs, byte for byte the output of sga preprocess -p 0, sga index, sga overlap -m (minOverlap) -e (1 - minIdentity) and sga assemble 0.10.15 (-x tipRounds, -l minTipLength, -b bubbleRounds, -d/-g/--max-indel, -r, --max-edges; reads shorter than 40 bases, with an ambiguous base or starting like a Sanger PCR-free primer (primerCheck) are dropped as sga preprocess does; dustFilter = --dust): contigs in -contigs.fa order on the SGA strand with contig-N ids and the -variants.fa text; where the real sga overlap exits on a substring read ("run sga rmdup") the duplicate / substring reads are removed first (sga filter duplicate check) and the overlap step runs again; a bubble whose branches tie in coverage (or with three or more branches) depends on heap-address order in the real program (std::set of search-node pointers) and follows the creation order here. Layout 'compact-unitig' (single-strand graphs, allowIndels, or on request) is the earlier route: Assembles reads with a string graph (Myers 2005; SGA, Simpson & Durbin 2012): removes contained reads, builds the overlap graph of dovetail edges with overhang lengths from the same overlap detection as assemble_olc (ungapped, or affine-gap with allowIndels), removes transitive edges with Myers' Algorithm 1 (fuzz, SGA default 10), removes short dead-end unitigs (tips shorter than minTipLength, SGA default 300; 0 = off) and bubbles (SGA SGSmoothingVisitor with the SGSearch breadth-first walk search: any set of walks from a node that converge on one node, at most maxBubbleWalks of them, each within maxBubbleDistance bases; the best-covered branch is kept when the others are within the divergence / gap-divergence / indel limits; the indel limit is SGA's cumulative gap length unless cumulativeIndelLength = false), optionally resolves small repeats (SGSmallRepeatResolveVisitor, smallRepeatResolveLength > 0, SGA --resolve-small), caps the edges per read (SGA --max-edges 128: reads above the cap become super repeats and lose all edges), and lays out the unbranched paths (unitigs) with the majority-vote consensus. Double-stranded by default (both orientations of every read are nodes; an edge and its twin are removed together; each contig/reverse-complement pair is reported once). Branch nodes (repeats longer than the reads) end unitigs, so no read is placed by guessing. Optionally detects overlaps with SGA's own FM-index search (overlapMethod = fm-index; same edges as the suffix array with identity 1.0 or fmIrreducibleOnly = false, so a performance choice) and removes duplicate edges as SGA's loader does (SGDuplicateVisitor). Reports the contigs, N50 / longest / total length, the sizes of the stages and SGA's graph-statistics lines (input and final graph).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L397](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L397)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input sequence reads. |
| `minOverlap` | integer | No | Minimum overlap length to accept (bp). Default null = 45, SGA overlap -m (DEFAULT_MIN_OVERLAP). |
| `minIdentity` | number | No | Minimum identity ratio for an overlap (and for containment) (0.0-1.0). Default null = 1.0 (exact), SGA overlap -e 0; lower it (e.g. 0.95 = -e 0.05) for approximate overlaps. |
| `minContigLength` | integer | No | Minimum contig length to keep (bp). Default null = 0: sga assemble exports every unitig. |
| `includeReverseComplement` | boolean | No | Treat reads as double-stranded DNA (default true): both orientations of every read are nodes. False = single-strand graph. |
| `allowIndels` | boolean | No | Allow insertions/deletions in overlaps (affine-gap overlap alignment, gapped layout consensus). Default false = ungapped Hamming overlaps. (default: false) |
| `matchScore` | number | No | allowIndels only: score of a compatible column (default 5, ABySS). |
| `mismatchScore` | number | No | allowIndels only: score of an incompatible column (default -4, ABySS). |
| `gapOpen` | number | No | allowIndels only: score of the first column of a gap, <= 0 (default -12, ABySS). |
| `gapExtend` | number | No | allowIndels only: score of each further gap column, <= 0 (default -4, ABySS). |
| `fuzz` | integer | No | Fuzz of Myers' transitive reduction (SGA FUZZ = 10), >= 0. (default: 10) |
| `minTipLength` | integer | No | Remove dead-end unitigs shorter than this many bases (SGA assemble -l; SGA default 300); 0 = no tip removal. (default: 300) |
| `tipRounds` | integer | No | Maximum tip-removal rounds (SGA -x, default 10). (default: 10) |
| `bubbleRounds` | integer | No | Bubble-removal rounds (SGA -b, default 3); 0 = keep every bubble. (default: 3) |
| `maxBubbleDivergence` | number | No | Remove a bubble only if every other branch differs from the kept one by at most this fraction of alignment columns (SGA -d, default 0.05). (default: 0.05) |
| `maxBubbleGapDivergence` | number | No | ... and by at most this fraction of gap columns (SGA -g, default 0.01). (default: 0.01) |
| `maxBubbleIndelLength` | integer | No | ... and with no indel longer than this (SGA --max-indel, default 20); see cumulativeIndelLength. (default: 20) |
| `cumulativeIndelLength` | boolean | No | true (default, SGA behaviour): the compared indel length is the total number of gap columns of the alignment (SGSmoothingVisitor accumulates gapLength over the CIGAR operations); false = longest single indel run. |
| `maxBubbleWalks` | integer | No | Most branches of a bubble (SGA MAX_WALKS, default 10). (default: 10) |
| `maxBubbleDistance` | integer | No | Longest bubble walk in bases (SGA MAX_DISTANCE, default 5000). (default: 5000) |
| `smallRepeatResolveLength` | integer | No | Small-repeat resolution (SGA assemble -r/--resolve-small=LEN): remove the shortest edge of a vertex when both ends differ from their longest overlap by more than LEN. 0 (default) = off, as SGA. |
| `maxEdges` | integer | No | Edge cap per read (SGA assemble --max-edges, default 128): a read with more edges than this and the reads it overlaps become super repeats and lose all edges. (default: 128) |
| `overlapMethod` | string | No | Overlap detection: 'suffix-array' (default; generalized suffix array) or 'fm-index' (SGA's own bidirectional FM-index search over A/C/G/T reads; with identity 1.0 the same edges, a performance choice; not with allowIndels). |
| `fmIrreducibleOnly` | boolean | No | overlapMethod = fm-index only: keep only irreducible overlaps like sga overlap (default false: all overlaps, then Myers reduction). |
| `fmSeedLength` | integer | No | overlapMethod = fm-index and minIdentity < 1: SGA overlap -l seed length (0 = computed so that every overlap within the error rate is found). (default: 0) |
| `fmSeedStride` | integer | No | overlapMethod = fm-index: SGA overlap -s seed stride (0 = the seed length). (default: 0) |
| `fmMaxSeeds` | integer | No | overlapMethod = fm-index and minIdentity < 1: abort the search of a read with more live seeds than this (-1 = never). (default: -1) |
| `removeDuplicateEdges` | boolean | No | SGA SGDuplicateVisitor (default true, as sga assemble's loader): of several edges of a vertex in one direction to the same neighbour vertex keep only the shortest, with twins. compact-unitig layout only. |
| `layout` | string | No | Contig layout: 'sga' (the real program: sga preprocess -p 0, sga overlap, sga assemble with its vertex hash order, step order, contig-N naming and strand; double-stranded and ungapped only) or 'compact-unitig' (the earlier compact-graph unitig route; single-strand and gapped graphs). Default null = sga, except compact-unitig when includeReverseComplement is false or allowIndels is true. With sga, fuzz, cumulativeIndelLength, maxBubbleWalks, maxBubbleDistance and removeDuplicateEdges have no sga assemble switch and must keep their defaults, and overlapMethod / fmIrreducibleOnly are fixed (sga overlap, irreducible overlaps). |
| `readIds` | array<string> | No | layout = sga only: read identifiers (the vertex hash keys, hence the contig order); default r0, r1, ... by input index. One unique id per read. |
| `primerCheck` | boolean | No | layout = sga only: the sga preprocess primer check (default true, as the program): drop a read whose first 14 bases occur in one of the two Sanger PCR-free primers; false = --no-primer-check. |
| `dustFilter` | boolean | No | layout = sga only: sga preprocess --dust (default off): drop low-complexity reads. |
| `dustThreshold` | number | No | dustFilter only: sga preprocess --dust-threshold (default 4.0). |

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

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L397](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs#L397)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
