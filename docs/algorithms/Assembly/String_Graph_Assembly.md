# String Graph Assembly (Myers 2005, SGA)

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-STRINGGRAPH-001 |
| Related Projects | Seqeron.Genomics.Alignment, Seqeron.Mcp.Alignment (`assemble_string_graph`) |
| Implementation Status | Implemented (SGA `assemble` clean-up: edge cap / super repeats, trim, small-repeat resolution, BFS variation smoothing; deviations in §6.2) |
| Last Reviewed | 2026-12-04 |

## 1. Overview

A **string graph** is the overlap graph of the non-contained reads from which every transitive edge has been removed
(Myers 2005 [1]). A walk in it spells a path of the genome; branch vertices mark repeats longer than the reads and end the
unbranched paths (**unitigs**), so, unlike the GREEDY layout of [OLC](Overlap_Layout_Consensus.md), no read is placed by
guessing. `SequenceAssembler.AssembleStringGraph` runs: (1) containment removal, (2) overlap graph with edge overhang lengths,
(3) Myers transitive edge reduction, (4) the SGA `assemble` graph clean-up (edge cap, tip trimming, small-repeat resolution, bubble smoothing; Simpson & Durbin 2012 [2]), (5) unitig layout and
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
4. **Clean-up (`CleanStringGraph`, SGA `assemble.cpp` order)**, on the transitively reduced graph:
   - **Edge cap** (`MaxEdges`, SGA `--max-edges` 128): edges are admitted in overlap order unless an endpoint read already has more than the cap; both reads then become *super repeats* and, at the end, lose
     all their edges (`createEdgesFromOverlap`, `SGSuperRepeatVisitor`).
   - **Compaction** (`Bigraph::simplify`): every unbranched chain becomes one vertex (coverage = sum of the reads' coverage; edge length = |target unitig| − overlap on the target).
   - **Tips** (`MinTipLength` default 300 = SGA `assemble.cpp:73` `trimLengthThreshold`, 0 = off; `TipRounds`): a vertex with no edge on one side (or isolated) shorter than `MinTipLength` is removed (`SGTrimVisitor`); rounds do not re-compact, as in SGA.
   - **Small repeats** (`SmallRepeatResolveLength` = SGA `-r LEN`, off by default): for a vertex with 2–10 edges in a direction the edge X→Y with the largest label (shortest overlap) is removed with its twin when Y
     has a longer other edge on that side and both overlap differences (X side, Y side) exceed LEN (`SGSmallRepeatResolveVisitor`); repeated until no change.
   - **Bubbles** (`BubbleRounds`, default 3; `SGSmoothingVisitor` + `SGSearch::findVariantWalks`): from every vertex with ≥ 2 edges in a direction a breadth-first walk tree is grown (≤ 500 tree nodes, no
     expansion beyond `MaxBubbleDistance` 5000 bases) until all branches share one vertex; the walks to that vertex (2 … `MaxBubbleWalks` 10, same end orientation, every edge of X, of the end vertex and of the
     inner vertices staying inside the walk set) are a bubble, simple (2 walks) or complex. The walk with the highest summed coverage of its inner vertices (first on ties) is kept; the others are removed when
     each interior (from the minimum overlap on X to the minimum overlap on Y) aligns to the kept one (global affine alignment, BLAST scoring, SGA `aln_param_blast`) with divergence ≤ `MaxBubbleDivergence` (0.05),
     gap-column fraction ≤ `MaxBubbleGapDivergence` (0.01) and indel length ≤ `MaxBubbleIndelLength` (20). As in SGA the indel length is the **cumulative** gap length of the alignment
     (`CumulativeIndelLength`, default true; false = longest single run). Walks with a single edge (an edge parallel to a path) are degenerate and never collapsed.
6. **Unitigs and consensus** — u → v is merged iff out(u) = 1 and in(v) = 1; each path is spelled by the shared
   `ComputeConsensus` layout code of `AssembleOLC` (contained reads included); each {contig, reverse complement} pair is reported once,
   as the smaller string. Cycles are reported as one path.

## 3. API

`SequenceAssembler.AssembleStringGraph(reads, parameters, includeReverseComplement = true, allowIndels = false, scoring = null, options = null)`,
`AssembleStringGraphWithSummary` (adds `StringGraphSummary`: contained reads, edges before/after reduction, tip / bubble reads, unitigs, complex bubbles, small-repeat edges, super-repeat reads),
`CleanStringGraph(nodeSequences, edges, coverage, doubleStranded, options)` (the clean-up on an explicit reduced graph),
`TransitiveReduceStringGraph(edges, nodeCount, fuzz = 10, doubleStranded = false)`, `StringGraphEdge`, `StringGraphOptions`.
MCP: `assemble_string_graph` ([doc](../../mcp/tools/alignment/assemble_string_graph.md)).
Implementation: [SequenceAssembler.StringGraph.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs).

## 4. Validation

Independent Python port of the SGA transitive reduction (`tools/review/oracles/B10/string_graph_oracle.py tr`): 1200 random string graphs
(random bidirected graphs and exact overlap graphs of genome reads on both strands, fuzz 0/3/10; 51 453 edges, 29 353 removed, 834 graphs
with at least one removal) give the same remaining edge set as C# in every case; 300 error-free read sets of random repeat-free genomes on
both strands reconstruct the canonical genome as exactly one contig. The clean-up (`cleanup` mode: edge cap, trim, small repeats, BFS smoothing with simple and complex bubbles; 600 graphs, 65 830 edges, 131 graphs with collapsed bubbles of which 26 complex, 93 with small-repeat removals, 23 with super repeats) is identical to C# in 600/600 cases. See [Evidence](../../Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md).

## 5. Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `MinOverlap`, `MinIdentity`, `MinContigLength` (AssemblyParameters; `null` = the string-graph default) | 45, 1.0, 0 | SGA `overlap -m` (`DEFAULT_MIN_OVERLAP 45`, `SGACommon.h:31`), `-e` 0 = exact (`overlap.cpp:64,94`); `sga assemble` has no contig-length filter. Overlap and containment thresholds. The former 20 / 0.9 / 100 stay available as explicit values |
| `MinContigLength` | 100 | contigs shorter than this are dropped |
| `includeReverseComplement` | true | bidirected graph over both strands |
| `allowIndels` | false | gapped overlaps (ABySS scoring) and gapped layout consensus |
| `Fuzz` | 10 | Myers fuzz |
| `MinTipLength` / `TipRounds` | 300 (0 = off) / 10 | tip removal (SGA `-l` default 300, `-x` 10; default flipped to 300 in R3-WP2, A20-2) |
| `BubbleRounds` | 3 | SGA `-b` |
| `MaxBubbleDivergence` / `MaxBubbleGapDivergence` / `MaxBubbleIndelLength` | 0.05 / 0.01 / 20 | SGA `-d` / `-g` / `--max-indel` |
| `CumulativeIndelLength` | true | SGA's cumulative `gapLength` (false: longest single indel) |
| `MaxBubbleWalks` / `MaxBubbleDistance` | 10 / 5000 | SGA `MAX_WALKS` / `MAX_DISTANCE` |
| `SmallRepeatResolveLength` | 0 (off) | SGA `-r/--resolve-small` |
| `MaxEdges` | 128 | SGA `--max-edges` |

## 6. Limitations and deviations

### 6.1 Limitations
Overlaps come from the existing all-pairs/seed-filtered detection (one longest overlap per ordered pair); there is no FM-index overlap step and no SGA read correction. Repeats longer than the reads
end unitigs (no read-pair resolution). The edge cap is applied to the reduced overlap graph in overlap-list order (SGA applies it to the ASQG file of `sga overlap`, which is already irreducible).

### 6.2 Deviations from SGA
- Tip removal follows SGA's default (`MinTipLength` = 300, `assemble.cpp` `trimLengthThreshold`; F341); 0 switches it off (SGA's 300 can also delete short genome-end unitigs, so toy genomes pass 0). Transitive reduction is on by default (SGA: `--transitive-reduction`, off, because `sga overlap` already writes an irreducible graph).
- Vertices are visited in read order (SGA: hash-map order, undefined); the branches of a bubble are ordered by creation in the search tree (SGA: by heap address, undefined; only matters for coverage ties).
- Walk strings are spelled in the oriented frame (SGA reverses the strings of antisense walks); the alignments are the same up to equal-score tie-breaking of the global aligner.
- `includeReverseComplement = false` is a directed variant of SGA's bigraph.
- Ties between equal-length edges are broken by target node (SGA's sort leaves them unspecified).
- Myers 2005 itself is **still not opened** (R4-WP1: academic.oup.com / PDF answer with a bot challenge, the article is not in PMC/Europe PMC; no author-hosted copy found); the transitive reduction (Algorithm 1, fuzz) is taken from SGA's source, which cites it. Simpson & Durbin 2012 (PMC3290790) could not be opened either (Europe PMC full-text REST answers HTTP 500, PMC pages a bot challenge, E-utilities return front matter only), so the `assemble` clean-up thresholds (tip 300, bubble limits, `--max-edges`, small-repeat resolution) rest on the SGA source alone. Simpson & Durbin 2010 (PMC2881401) was opened in full and is consistent with the string-graph model used here (see ASSEMBLY-STRINGGRAPH-001-Evidence, R4-WP1 section).

## References

1. Myers EW. 2005. The fragment assembly string graph. *Bioinformatics* 21(Suppl 2):ii79–ii85. https://doi.org/10.1093/bioinformatics/bti1114
2. Simpson JT, Durbin R. 2012. Efficient de novo assembly of large genomes using compressed data structures. *Genome Res* 22:549–556. https://doi.org/10.1101/gr.126953.111
3. SGA source, https://github.com/jts/sga: `src/StringGraph/SGVisitors.cpp`, `SGSearch.cpp`, `SGA/assemble.cpp` (read 2026-12-03); 2026-12-04 additionally `GraphSearchTree.h`, `SGSearch.h`, `SGAlgorithms.cpp`, `SGUtil.cpp`, `SGWalk.cpp`, `Bigraph/{Bigraph,Vertex,Edge}.cpp`.
