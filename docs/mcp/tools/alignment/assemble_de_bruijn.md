# assemble_de_bruijn

Assembles input reads using a de Bruijn graph: shreds reads into their distinct k-mers (case-insensitive; coverage adds no edges; Velvet read rule: every non-ACGT symbol is read as A), builds the (k-1)-mer node graph, and outputs every maximal non-branching path (unitig) and isolated cycle as a contig (Compeau & Pevzner; Velvet), then reports assembly statistics. Double-stranded by default (Velvet records each k-mer together with its reverse complement, so reads from both strands join; each contig/reverse-complement pair is reported once); set includeReverseComplement = false for the single-strand textbook model (Rosalind BA3K/BA3M). Velvet graph cleaning (Zerbino & Birney 2008; velvetg): tip clipping is ON by default (clipTips; dead-end unitigs shorter than minTipLength k-mers, default 2k, that are a multiplicity minority or - second stage - of any multiplicity, which also drops isolated unitigs shorter than 2k k-mers); the coverage cut-off (-cov_cutoff) removes unitigs whose integer quotient total k-mer coverage / length is below coverageCutoff, and autoCoverageCutoff uses Velvet's estimate (length-weighted median unitig coverage / 2). Bubble removal (Velvet Tour Bus, correctGraph; removeBubbles, ON by default) runs between the two tip stages: where two paths of at most maxBubbleLength bp (default 100, Velvet -max_branch_length) join, are explored in order of arc time (node length / arc multiplicity) and their sequences agree (longest-common-subsequence score >= longer length - maxBubbleGaps [3] and 1 - score/length <= maxBubbleDivergence [0.2]), the slower (lower-multiplicity) branch is merged into the faster and its coverage added. Set clipTips = false and removeBubbles = false for the uncleaned textbook contigs. Arcs are Velvet's read-consecutive arcs by default (arcsFromReadAdjacencyOnly = true: a (k-1)-overlap that no read spans is not an arc); arcsFromReadAdjacencyOnly = false gives the textbook k-mer-composition graph with all (k-1)-overlaps (Rosalind BA3K/BA3M; reads of exactly k bases).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_de_bruijn` |
| **Method ID** | `SequenceAssembler.AssembleDeBruijn` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Assembles input reads using a de Bruijn graph: shreds reads into their distinct k-mers (case-insensitive; coverage adds no edges; Velvet read rule: every non-ACGT symbol is read as A), builds the (k-1)-mer node graph, and outputs every maximal non-branching path (unitig) and isolated cycle as a contig (Compeau & Pevzner; Velvet), then reports assembly statistics. Double-stranded by default (Velvet records each k-mer together with its reverse complement, so reads from both strands join; each contig/reverse-complement pair is reported once); set includeReverseComplement = false for the single-strand textbook model (Rosalind BA3K/BA3M). Velvet graph cleaning (Zerbino & Birney 2008; velvetg): tip clipping is ON by default (clipTips; dead-end unitigs shorter than minTipLength k-mers, default 2k, that are a multiplicity minority or - second stage - of any multiplicity, which also drops isolated unitigs shorter than 2k k-mers); the coverage cut-off (-cov_cutoff) removes unitigs whose integer quotient total k-mer coverage / length is below coverageCutoff, and autoCoverageCutoff uses Velvet's estimate (length-weighted median unitig coverage / 2). Bubble removal (Velvet Tour Bus, correctGraph; removeBubbles, ON by default) runs between the two tip stages: where two paths of at most maxBubbleLength bp (default 100, Velvet -max_branch_length) join, are explored in order of arc time (node length / arc multiplicity) and their sequences agree (longest-common-subsequence score >= longer length - maxBubbleGaps [3] and 1 - score/length <= maxBubbleDivergence [0.2]), the slower (lower-multiplicity) branch is merged into the faster and its coverage added. Set clipTips = false and removeBubbles = false for the uncleaned textbook contigs. Arcs are Velvet's read-consecutive arcs by default (arcsFromReadAdjacencyOnly = true: a (k-1)-overlap that no read spans is not an arc); arcsFromReadAdjacencyOnly = false gives the textbook k-mer-composition graph with all (k-1)-overlaps (Rosalind BA3K/BA3M; reads of exactly k bases).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L363](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L363)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input sequence reads. |
| `kmerSize` | integer | No | K-mer size used to build the de Bruijn graph (>= 2; odd recommended with includeReverseComplement). Default 31: a Seqeron convenience, velveth has no default. (default: 31) |
| `minContigLength` | integer | No | Minimum contig length to keep (bp). Default null = 2k - 1, Velvet velvetg -min_contig_lgth default (run2.c:580-583: nodes of at least k k-mers; the help text says 2k). |
| `includeReverseComplement` | boolean | No | Treat reads as double-stranded DNA: add each k-mer's reverse complement (Velvet; default true). False = forward strand only (Rosalind BA3M single-strand model). (default: true) |
| `clipTips` | boolean | No | Velvet tip clipping (clipTips_pg + clipTipsHard; default true). False keeps every unitig (textbook contigs). (default: true) |
| `minTipLength` | integer | No | Tip length cut-off in k-mers; 0 = Velvet's 2 * kmerSize. A dead-end chain shorter than this is a tip. (default: 0) |
| `coverageCutoff` | number | No | Velvet -cov_cutoff: remove unitigs whose integer quotient (total k-mer coverage / length in k-mers) is below this value; 0 = off. (default: 0) |
| `autoCoverageCutoff` | boolean | No | Velvet -cov_cutoff auto: cut-off = length-weighted median unitig coverage / 2 (used only when coverageCutoff is 0). (default: false) |
| `removeBubbles` | boolean | No | Velvet Tour Bus bubble removal (correctGraph; default true - velvetg always runs it). False keeps every bubble branch. (default: true) |
| `maxBubbleLength` | integer | No | Velvet -max_branch_length: longest bubble branch (sum of the node lengths after the divergence node, in k-mers = bp), default 100; the Dijkstra walk gives up after 2x this many nodes. (default: 100) |
| `maxBubbleDivergence` | number | No | Velvet -max_divergence: maximum divergence 1 - LCS/length between the two branches of a bubble, in [0, 1], default 0.2. (default: 0.2) |
| `maxBubbleGaps` | integer | No | Velvet -max_gap_count: the two branches must share at least (longer length - this) characters in their longest common subsequence, default 3. (default: 3) |
| `arcsFromReadAdjacencyOnly` | boolean | No | Velvet read-consecutive arcs (preGraphConstruction.c connectPreNodes): two k-mers are joined only when consecutive in a read (a (k+1)-mer of a read); a (k-1)-overlap that no read spans is no arc, so reads overlapping by only k-1 bases (or reads of exactly k bases) are not joined. Tip clipping, bubble removal and the coverage cut-off run on that arc set. Default true (as Velvet); false = every (k-1)-overlap of the k-mer set is an arc (textbook k-mer-composition de Bruijn graph, Rosalind BA3M). (default: true) |
| `explicitTourBus` | boolean | No | Velvet's explicit node / arc Tour Bus (correctedGraph.c run on an explicit node / arc / passage-marker graph, graph.c + passageMarker.c + concatenatedGraph.c): arc moves of remapBackOfNodeArcsOntoNeighbour, the Dijkstra identity swap of remapBackOfNodeTimesOntoNeighbour, remapEmptyPathOntoMiddlePath, concatenateTodoLists ticket merging, the foldSymmetricalNode arc re-pointing and hairpin arc, and Velvet's extractSequence (the join node is not compared). Default true (as Velvet); false = the earlier unitig-graph model of the bubble removal (which also compared the join node and did not move arcs). Needs includeReverseComplement (twin nodes): the single-strand model always uses the unitig-graph model. Only used when removeBubbles is true. (default: true) |
| `readOrderNodeNumbering` | boolean | No | Velvet node numbering by read order (velveth roadmaps, preGraphConstruction.c, concatenatedPreGraph.c, graphReConstruction.c): the explicit Tour Bus runs on Velvet's own graph of the reads, so node ids and arc-list order (the heap tie order and the starting strand) are the read-order ones; stretches of k-mers seen once at the end of a read have no pre-node there and stay as they are. False = the unitig graph (node pair j = j-th spelling in ordinal order). Used with explicitTourBus, double-stranded read arcs. (default: true) |
| `velvetNodeContigs` | boolean | No | Velvet keeps the assembly on its node graph after the Tour Bus (run2.c: concatenateGraph, clipTipsHard, -cov_cutoff = removeLowCoverageNodesAndDenounceDubiousReads, clipTipsHard) and reports the NODES as contigs (exportLongNodeSequences, expandNode), so arcs between nodes whose overlaps differ (arcs the Tour Bus re-pointed) are not lost. Default true (as Velvet, which has only this path since run2.c). False = the earlier route that re-enters through the k-mer set: those arcs are lost and node sequences are re-derived from k-mers, but the stretches of k-mers seen once at the end of a read (for which Velvet makes no node, so they are absent from true) are kept. Used for every read-order explicit Tour Bus assembly with odd k (F880; before it was used only when the Tour Bus merged at least one bubble, and every other assembly kept the stretches seen once at the end of a read that Velvet drops: real velvetg 1.2.10 equals this route on 90/90 generated assemblies, the earlier behaviour on 54/90). (default: true) |
| `velvethHashLength` | boolean | No | Use the hash length velveth really uses (run.c): a kmerSize above 31 is reduced to 31 and an even one is decremented ("Velvet can't work with even length k-mers ... We'll use k-1"), the default minimum contig length 2k-1 follows the used k. Default true since R21a (as velveth always does); false = kmerSize exactly as given (an even k then uses the k-mer route, k above 31 stays). (default: true) |
| `engine` | string | No | Assembler: "velvet" (default; the Velvet-model options above apply) or "abyss" = the ABySS 2.3.7 `ABYSS` k-mer assembler (distinct k-mers, adjacency of every (k-1)-overlap, erosion of blunt ends, tip trimming, low-coverage contig removal, bubble popping, branch-point splitting); only kmerSize and the abyss* options are used then, contigs are reported once per strand pair in sorted order. Verified against the real binary (apt abyss 2.3.7). |
| `abyssErode` | integer | No | engine=abyss, ABYSS -e: erode ends of blunt contigs below this k-mer coverage; omitted = round(minCov) from the coverage histogram, 0 = off. |
| `abyssErodeStrand` | integer | No | engine=abyss, ABYSS -E: erode k-mers below this coverage on either strand; omitted = 0 when minCov <= 2, else 1. |
| `abyssTrimLength` | integer | No | engine=abyss, ABYSS -t: longest tip trimmed; omitted = k, 0 = off. |
| `abyssCoverage` | number | No | engine=abyss, ABYSS -c: remove contigs with mean k-mer coverage below this; omitted = minCov from the histogram, 0 = off. |
| `abyssKmerCoverage` | integer | No | engine=abyss, ABYSS --kc: remove k-mers seen fewer than this many times (default 0). |
| `abyssBubbleLength` | integer | No | engine=abyss, ABYSS -b: pop bubbles shorter than this many bases (must exceed k); omitted = 3k, 0 = off. |
| `abyssStrandSpecific` | boolean | No | engine=abyss, ABYSS --SS: strand-specific assembly (no reverse-complement merging). (default: false) |
| `emulatePackagedVelvetgUnguardedRead` | boolean | No | Velvet engine: the packaged velvetg 1.2.10 binary's cleanUpRedundancy read (F1190; differs only for reads with an A^k stretch). Default true (the real binary); false = the published guarded text. (default: true) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `contigs` | array<string> | Assembled contig sequences. |
| `totalReads` | integer | Number of input reads. |
| `assembledReads` | integer | Reads (non-ACGT read as A) with at least one k-mer (either strand with `includeReverseComplement`) in a reported contig (Velvet `usedReads`). |
| `n50` | number | N50 contig length. |
| `longestContig` | integer | Longest contig length (bp). |
| `totalLength` | integer | Total assembled length (bp). |

## Errors

| Code | Message |
|------|---------|
| 4001 | Assembly failed |

## Examples

### Example 1: Overlapping reads (single strand)

**Tool Call:**
```json
{
  "tool": "assemble_de_bruijn",
  "arguments": {
    "reads": [
      "ATGGCGT",
      "GGCGTGCA"
    ],
    "kmerSize": 4,
    "minContigLength": 4,
    "includeReverseComplement": false
  }
}
```

**Response:**
```json
{
  "contigs": [
    "ATGGCGTGCA"
  ],
  "totalReads": 2,
  "assembledReads": 2,
  "n50": 10,
  "longestContig": 10,
  "totalLength": 10
}
```

### Example 1b: Branching graph yields unitigs (single strand)

`AAACCC`, `AACCCG` at k = 3 with `includeReverseComplement: false`: the nodes AA and CC carry self-loops
(not 1-in-1-out), so the contigs are `AAA`, `AACC`, `CCC`, `CCG` (totalLength 13, longestContig 4, n50 3).

### Example 1c: Double-stranded default

`GATTACAGGT`, `TAAGGACCTG` at k = 5 (defaults): the second read is the reverse complement of the genome's
3' half, so the strands join into `GATTACAGGTCCTTA` (the pair {contig, reverse complement} is reported once, as
the ordinally smaller string); with `includeReverseComplement: false` the result is the two input reads.

### Example 1d: Non-ACGT symbols

`ACGTNGGTCA` at k = 4 with `includeReverseComplement: false` gives `ACGTAGGTCA`: as in Velvet's read loader
(`velvetifySequence` + `writeNucleotide`) every symbol other than A/C/G/T is read as A.

### Example 1e: Tip clipping (default) and the coverage cut-off

Two reads at 2x coverage plus one erroneous read whose last base differs (a one-k-mer tip, k = 7; genome
`GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCA`): the default `clipTips` returns the 50-nt genome; with
`clipTips: false` the tip stays as an extra unitig. `coverageCutoff` removes unitigs whose integer quotient
(total k-mer coverage / length in k-mers) is below the value (Velvet `-cov_cutoff`); `autoCoverageCutoff`
uses `estimated_cov / 2`. Note that the default clipping also removes isolated unitigs shorter than 2k
k-mers (Velvet `clipTipsHard`), so short textbook examples need `clipTips: false`.

### Example 1f: Bubble removal (Tour Bus, default)

A 60-nt genome (`GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTT`) tiled by 24-nt reads at 3x plus one
copy of a variant with C to A at index 30, k = 7: the variant is a bubble whose branch has multiplicity 3 against 9, so
the default assembly (`removeBubbles` true) is the single genome contig (reported as the smaller strand,
`AAGCACCCTCTCCTCGGACTCAGGGGCCGGGGTTGGAGTGAGCAGTGTAGACTGTGATCC`), while `removeBubbles: false` leaves the flanks and
the two 13-nt branches (4 contigs). The compared paths are the two 7-character branches (Velvet's `extractSequence` stops before the join node) sharing
6 characters: `maxBubbleLength` below 7, `maxBubbleDivergence` below 1/7 (0.14 keeps the bubble, 0.15 merges it) or `maxBubbleGaps` 0 keep the bubble.
`explicitTourBus: false` (the earlier unitig-graph model) compared the 24-character join node as well (31 characters, 30 shared) and merged at any divergence of at least 1/31.
As in Velvet, the walk starts at the nodes of highest outgoing arc multiplicity and a bubble is only found when the walk
reaches it before its destination has been visited, so ties in multiplicity can leave a bubble in place.

### Example 2: Empty read set

**Tool Call:**
```json
{
  "tool": "assemble_de_bruijn",
  "arguments": {
    "reads": [],
    "kmerSize": 3,
    "minContigLength": 3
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

With k = 4 the reads `ATGGCGT` and `GGCGTGCA` share the 4-mers `GGCG` and `GCGT`, which are
counted once; the distinct 4-mers form one non-branching path of 3-mer nodes that spells
`ATGGCGTGCA` (Compeau & Pevzner BA3K/BA3M; Velvet; single strand). With the default
double-stranded graph, reads `GATTACAGGT` and `TAAGGACCTG` (k = 5) join into `GATTACAGGTCCTTA`.

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L363](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L363)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)

### Example 1g: Read-consecutive arcs (Velvet)

Two reads of exactly k = 4 bases that overlap by k-1 = 3 (`ACGT`, `CGTT`), `clipTips: false`, `removeBubbles: false`, `includeReverseComplement: false`: with `arcsFromReadAdjacencyOnly: false` (textbook k-mer-composition graph) they join (`ACGTT`); by default (`true`, Velvet) no read spans the (k+1)-mer `ACGTT`, so there is no arc and the contigs are `ACGT` and `CGTT` (Velvet `connectPreNodes` creates arcs only between consecutive k-mers of one read).
