# String Graph Assembly (Myers 2005, SGA)

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-STRINGGRAPH-001 |
| Related Projects | Seqeron.Genomics.Alignment, Seqeron.Mcp.Alignment (`assemble_string_graph`) |
| Implementation Status | Implemented (transitive reduction exact port of SGA; tip/bubble removal follow SGA with the deviations in §6.2) |
| Last Reviewed | 2026-12-03 |

## 1. Overview

A **string graph** is the overlap graph of the non-contained reads from which every transitive edge has been removed
(Myers 2005 [1]). A walk in it spells a path of the genome; branch vertices mark repeats longer than the reads and end the
unbranched paths (**unitigs**), so, unlike the GREEDY layout of [OLC](Overlap_Layout_Consensus.md), no read is placed by
guessing. `SequenceAssembler.AssembleStringGraph` runs: (1) containment removal, (2) overlap graph with edge overhang lengths,
(3) Myers transitive edge reduction, (4) tip and simple-bubble removal (SGA, Simpson & Durbin 2012 [2]), (5) unitig layout and
majority-vote consensus. It returns the same `AssemblyResult` as `AssembleOLC`.

## 2. Method

1. **Containment** — the same `FindContainer` rule as `AssembleOLC` (a read is contained when a length-|r| window of a dominating
   read, on either strand, has identity ≥ `MinIdentity`). Contained reads are not vertices; they are placed inside their container
   for the consensus and counted in `AssembledReads`.
2. **Overlap graph** — dovetail edges from `FindAllOverlaps` (ungapped) or `FindAllOverlapsGapped` (`allowIndels`) over the oriented
   reads. Double-stranded (default): both orientations of every read are nodes (node id = read·2 + orientation, twin = id ^ 1); an
   edge u → v has the twin rc(v) → rc(u). Edge length (**overhang**) = |v| − overlap length in v: the number of bases appended when
   the walk enters v.
3. **Transitive reduction (Myers Algorithm 1, fuzz)** — for each node v, with out-edges sorted by (overhang, target) and
   `longest = max overhang + fuzz`: stage 1 marks an out-neighbour x of v eliminated if v → w → x with
   `len(v,w) + len(w,x) ≤ longest` for an in-play neighbour w; stage 2 marks x eliminated if `w → x` is the shortest edge of w or
   `len(w,x) < fuzz`. Decisions use the original graph; an eliminated edge is removed together with its twin. `TransitiveReduceStringGraph`
   exposes this on explicit edge lists. Default fuzz 10 = SGA `FUZZ`.
4. **Tips** (opt-in, `MinTipLength`): a unitig with no edge at one end and shorter than `MinTipLength` bases is removed (SGA
   `SGTrimVisitor` on compacted unitigs), up to `TipRounds` rounds.
5. **Simple bubbles** (`BubbleRounds`, default 3; SGA `SGSmoothingVisitor`): node X with ≥ 2 out-edges whose branches are
   unbranched chains converging on one node Y (in(Y) = branch count, ≤ 10 branches, each ≤ 5000 bases, none a direct X → Y edge).
   The branch with the highest summed read coverage of its inner nodes (first on ties) is kept; the others are removed when each
   spelled interior (from the minimum overlap on X to the minimum overlap on Y) aligns to the kept one (global affine alignment, BLAST
   scoring, as SGA `aln_param_blast`) with divergence ≤ `MaxBubbleDivergence` (0.05), gap-column fraction ≤ `MaxBubbleGapDivergence`
   (0.01) and longest indel run ≤ `MaxBubbleIndelLength` (20).
6. **Unitigs and consensus** — u → v is merged iff out(u) = 1 and in(v) = 1; each path is spelled by the shared
   `ComputeConsensus` layout code of `AssembleOLC` (contained reads included); each {contig, reverse complement} pair is reported once,
   as the smaller string. Cycles are reported as one path.

## 3. API

`SequenceAssembler.AssembleStringGraph(reads, parameters, includeReverseComplement = true, allowIndels = false, scoring = null, options = null)`,
`AssembleStringGraphWithSummary` (adds `StringGraphSummary`: contained reads, edges before/after reduction, tip / bubble reads, unitigs),
`TransitiveReduceStringGraph(edges, nodeCount, fuzz = 10, doubleStranded = false)`, `StringGraphEdge`, `StringGraphOptions`.
MCP: `assemble_string_graph` ([doc](../../mcp/tools/alignment/assemble_string_graph.md)).
Implementation: [SequenceAssembler.StringGraph.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs).

## 4. Validation

Independent Python port of the SGA transitive reduction (`tools/review/oracles/B10/string_graph_oracle.py`): 1200 random string graphs
(random bidirected graphs and exact overlap graphs of genome reads on both strands, fuzz 0/3/10; 51 453 edges, 29 353 removed, 834 graphs
with at least one removal) give the same remaining edge set as C# in every case; 300 error-free read sets of random repeat-free genomes on
both strands reconstruct the canonical genome as exactly one contig. See [Evidence](../../Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md).

## 5. Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `MinOverlap`, `MinIdentity` (AssemblyParameters) | 20, 0.9 | overlap and containment thresholds (as `AssembleOLC`) |
| `MinContigLength` | 100 | contigs shorter than this are dropped |
| `includeReverseComplement` | true | bidirected graph over both strands |
| `allowIndels` | false | gapped overlaps (ABySS scoring) and gapped layout consensus |
| `Fuzz` | 10 | Myers fuzz |
| `MinTipLength` / `TipRounds` | 0 (off) / 10 | tip removal (SGA `-l` default 300, `-x` 10) |
| `BubbleRounds` | 3 | SGA `-b` |
| `MaxBubbleDivergence` / `MaxBubbleGapDivergence` / `MaxBubbleIndelLength` | 0.05 / 0.01 / 20 | SGA `-d` / `-g` / `--max-indel` |

## 6. Limitations and deviations

### 6.1 Limitations
Overlaps come from the existing all-pairs/seed-filtered detection (one longest overlap per ordered pair); there is no FM-index overlap
step and no SGA `--max-edges` cap. Repeats longer than the reads end unitigs (no read-pair or small-repeat resolution). Complex bubbles
(non-simple branch structures), SGA's `SGSmallRepeatResolveVisitor`, super-repeat edge deletion and SGA's per-read/FM-index correction are not implemented.

### 6.2 Deviations from SGA
- Tip removal is opt-in (default 0): SGA's default 300 bases would also delete short genome-end unitigs.
- SGA's bubble search uses a breadth-first search tree (≤ 500 nodes) that finds any converging walk set; here only branches that are unbranched
  chains (inner nodes in = out = 1) are recognised, which is the "simple bubble" of the task and the usual case after transitive reduction.
- SGA accumulates `gapLength` across CIGAR operations when computing the longest indel (`maxGapLength = gapLength`); here the longest single
  indel run is used (the documented meaning of `--max-indel`).
- Ties between equal-length edges are broken by target node (SGA's sort leaves them unspecified).
- Myers 2005 itself was **not opened** (publisher pages blocked); the transitive reduction is taken from SGA's source, which cites it.

## References

1. Myers EW. 2005. The fragment assembly string graph. *Bioinformatics* 21(Suppl 2):ii79–ii85. https://doi.org/10.1093/bioinformatics/bti1114
2. Simpson JT, Durbin R. 2012. Efficient de novo assembly of large genomes using compressed data structures. *Genome Res* 22:549–556. https://doi.org/10.1101/gr.126953.111
3. SGA source, https://github.com/jts/sga: `src/StringGraph/SGVisitors.cpp`, `SGSearch.cpp`, `SGA/assemble.cpp` (read 2026-12-03).
