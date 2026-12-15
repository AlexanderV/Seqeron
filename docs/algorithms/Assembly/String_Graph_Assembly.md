# String Graph Assembly (Myers 2005, SGA)

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-STRINGGRAPH-001 |
| Related Projects | Seqeron.Genomics.Alignment, Seqeron.Mcp.Alignment (`assemble_string_graph`) |
| Implementation Status | Implemented (SGA `assemble` clean-up: edge cap / super repeats, trim, small-repeat resolution, BFS variation smoothing; deviations in §6.2) |
| Last Reviewed | 2026-12-05 |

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
2. **Overlap graph** — dovetail edges from `FindAllOverlaps` (ungapped, generalized suffix array) or `FindAllOverlapsGapped` (`allowIndels`) over the oriented
   reads, or — `StringGraphOptions.OverlapMethod = FmIndex` — from SGA's own FM-index search (§2.1). Double-stranded (default): both orientations of every read are nodes (node id = read·2 + orientation, twin = id ^ 1); an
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
   - **Duplicate edges** (`RemoveDuplicateEdges`, default on; `SGDuplicateVisitor` / `Vertex::markDuplicateEdges`, run by `SGUtil::loadASQG` after the super-repeat visitor): of several edges of a vertex in one direction to the same
     neighbour *vertex* (either orientation) only the shortest is kept; the others are deleted with their twins (`RemoveDuplicateStringGraphEdges`).
   - **Statistics** (`SGGraphStatsVisitor`, `GetStringGraphStats`): vertices, edges (sense + antisense entries), islands, tips, monobranch / dibranch, simple, summed edge length — reported for the graph entering the clean-up and for the final compacted graph
     (`StringGraphSummary.InputStats` / `FinalStats`; `ToString()` is SGA's printf line).
6. **Unitigs and consensus** — u → v is merged iff out(u) = 1 and in(v) = 1; each path is spelled by the shared
   `ComputeConsensus` layout code of `AssembleOLC` (contained reads included); each {contig, reverse complement} pair is reported once,
   as the smaller string. Cycles are reported as one path.

### 2.1 FM-index overlap step (`FindOverlapsFmIndex`, SGA `sga index` + `sga overlap`)

`ReadFmIndex` is the index of `sga index`: the BWT of the `$`-terminated reads (`$ < A < C < G < T`, read-start suffixes that are equal up to `$` ordered by read id) and the BWT of the reversed reads, with checkpointed occurrence
counts (`getOcc`/`getFullOcc`) and backward search (`findInterval`, `updateInterval`, `countSequenceOccurrences` for both strands). The suffix array that sorts the suffixes is the shared `ReadSuffixArray` of the suffix-array path.
`FindOverlapsFmIndex(reads, minOverlap, errorRate, options)` follows `OverlapAlgorithm::overlapRead`:

- **Exact** (`errorRate` ≤ 0.0001, `setExactModeOverlap`): `findOverlapBlocksExact` searches the read, its complement (reverse BWT), its reverse complement and its reverse with bidirectional interval pairs (`updateBothL/R`); every suffix of length ≥ `minOverlap`
  whose `$`-probe is non-empty becomes an overlap block (a suffix-array interval of target reads). A full-length match marks the read as a substring (a DNA symbol before/after the interval) or as a containment block (identical reads).
  Blocks are made maximal per target read (`removeSubMaximalBlocks`/`resolveOverlap`) and, with `IrreducibleOnly`, transitive blocks are removed by extending all blocks of the longest overlap right until a `$` (`_processIrreducibleBlocksExactIterative`).
- **Inexact** (`errorRate` > 0.0001): `findOverlapBlocksInexact` seeds the end of the read (`calculateSeedParameters`: seed length from `minOverlap` and the error rate, stride = length; `SeedLength`/`SeedStride` override = `sga overlap -l/-s`), extends the seeds
  exactly to the right, then to the left allowing mismatches while `z < ⌊errorRate · |read|⌋`, and records a block at every left position whose mismatch rate is ≤ `errorRate` (tolerance 1e-6 as `isErrorRateAcceptable`). With `IrreducibleOnly` the blocks are extended
  to the right and compared by their search histories (`_processIrreducibleBlocksInexact`, `calculateBlockErrorRate`, `SearchHistoryVector::countDifferences`). `MaxSeeds` aborts a read with too many live seeds (it then has no overlaps).
- Output: dovetail overlaps (node id = read · 2 + orientation; the same suffix/prefix relation as the oriented all-pairs scan), `IsSubstring`, `Identical` pairs, `ContainedReads`, `SearchAborted`.

With `errorRate` = 0 and `IrreducibleOnly` = false the overlaps are exactly the suffix-array overlaps (differential test, 2400 random read sets), so choosing `OverlapMethod.FmIndex` in `AssembleStringGraph` changes only running time; the suffix array stays the default. SGA's own method is the FM-index
(compressed, run-length encoded BWT, built by `sga index`) and keeps its memory small on large inputs; this implementation holds plain arrays. Measured on 20 000 reads × 100 bp (18 147 after containment removal, `minOverlap` 45, exact, Debug build): suffix array 3.5 s, FM index 7.6 s, FM index with the irreducible filter 8.8 s (36 290 instead of 363 468 edges). With identity < 1 the FM search finds every overlap within the error rate that the seed guarantee covers (the brute-force comparison in
`sga_fmindex_oracle.py brute-check` misses none on its corpus); it is not identical to the suffix-array `FindAllOverlapsApproximate` in the corner cases where SGA's seed arithmetic is not exhaustive. In the pipeline the error rate is `1 − MinIdentity`; SGA accepts an overlap when `mismatches / length − 0.000001 ≤ errorRate` (a 1e-6 tolerance), the suffix-array path when `(L − mismatches) / L ≥ MinIdentity` exactly, so overlaps exactly on the threshold can differ in floating-point corner cases. The minimum overlap is at least 2 (SGA's exact search starts at 2-base suffixes). `IrreducibleOnly` (SGA default) returns a subset of the overlaps, so edges
and edge-cap decisions can differ from the all-overlaps path; the Myers reduction that follows still runs.

## 3. API

`SequenceAssembler.AssembleStringGraph(reads, parameters, includeReverseComplement = true, allowIndels = false, scoring = null, options = null)`,
`AssembleStringGraphWithSummary` (adds `StringGraphSummary`: contained reads, edges before/after reduction, tip / bubble reads, unitigs, complex bubbles, small-repeat edges, super-repeat reads, duplicate edges, input / final graph statistics),
`FindOverlapsFmIndex` / `ReadFmIndex` / `FmOverlapOptions` / `FmOverlapResult` / `OverlapMethod`, `GetStringGraphStats`, `RemoveDuplicateStringGraphEdges`, `RemoveContainedStringGraphVertices` (SGA `SGContainRemoveVisitor`, the branch that needs no remodelling), `ProcessSgaStringGraph` (the remodelling branch, `SGIdenticalRemoveVisitor`, ASQG loader),
`CleanStringGraph(nodeSequences, edges, coverage, doubleStranded, options)` (the clean-up on an explicit reduced graph),
`TransitiveReduceStringGraph(edges, nodeCount, fuzz = 10, doubleStranded = false)`, `StringGraphEdge`, `StringGraphOptions`.
MCP: `assemble_string_graph` ([doc](../../mcp/tools/alignment/assemble_string_graph.md)), `find_overlaps_fm_index` ([doc](../../mcp/tools/alignment/find_overlaps_fm_index.md)), `string_graph_stats` ([doc](../../mcp/tools/alignment/string_graph_stats.md)), `clean_string_graph`.
Implementation: [SequenceAssembler.StringGraph.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.StringGraph.cs).

## 4. Validation

Independent Python port of the SGA transitive reduction (`tools/review/oracles/B10/string_graph_oracle.py tr`): 1200 random string graphs
(random bidirected graphs and exact overlap graphs of genome reads on both strands, fuzz 0/3/10; 51 453 edges, 29 353 removed, 834 graphs
with at least one removal) give the same remaining edge set as C# in every case; 300 error-free read sets of random repeat-free genomes on
both strands reconstruct the canonical genome as exactly one contig. The clean-up (`cleanup` mode: edge cap, trim, small repeats, BFS smoothing with simple and complex bubbles; 600 graphs, 65 830 edges, 131 graphs with collapsed bubbles of which 26 complex, 93 with small-repeat removals, 23 with super repeats) is identical to C# in 600/600 cases. FM-index (`tools/review/oracles/B10/sga_fmindex_oracle.py`, an independent transcription of `OverlapAlgorithm.cpp`, `OverlapBlock.cpp`, `BWTAlgorithms.h`, `SearchHistory.cpp` with a naive suffix sort): 320 cases (BWT / reverse BWT / suffix array / backward-search intervals; exact and inexact overlaps, all and irreducible, one and both strands, seed options, `maxSeeds` aborts) equal in edges, `isSubstring`, identical pairs, contained reads and aborts; the oracle's exact exhaustive output equals the brute-force definition on every substring-free case. Visitors (`sga_visitors_oracle.py`): 400 bidirected graphs, statistics / duplicate removal (946 edges removed in 209 graphs) / contained-vertex removal equal. See [Evidence](../../Evidence/ASSEMBLY-STRINGGRAPH-001-Evidence.md).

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
| `RemoveDuplicateEdges` | true | SGA `SGDuplicateVisitor` |
| `OverlapMethod` | `SuffixArray` | `FmIndex` = SGA's FM-index search (same edges when not irreducible; performance only) |
| `FmIrreducibleOnly` | false | keep only irreducible overlaps (`sga overlap` default) |
| `FmSeedLength` / `FmSeedStride` / `FmMaxSeeds` | 0 / 0 / −1 | SGA `overlap -l` / `-s`, seed-count abort (identity < 1) |

## 6. Limitations and deviations

### 6.1 Limitations
Overlaps come from the suffix-array detection (one longest overlap per ordered pair) or, opt-in, the FM-index step; the FM index uses plain arrays, not SGA's run-length-encoded BWT (memory, not results), requires reads over A, C, G, T and does not support gapped overlaps.
`sga correct` (k-mer read correction) is a separate SGA stage, not part of the `sga assemble` pipeline of `assemble.cpp`, and is not implemented here (`SGErrorCorrectVisitor` and `SGPopBubbleVisitor` do not exist in SGA master; the bubble visitor is `SGSmoothingVisitor`).
`SGContainRemoveVisitor`'s remodelling of a transitively reduced graph is `ProcessSgaStringGraph` (R6-WP2, F693-F695): the pipeline of `assemble_string_graph` removes contained reads before the graph is built, `ProcessSgaStringGraph` is SGA's own order (load the ASQG graph, then remove contained vertices with remodelling). It loads vertices and overlaps as `SGUtil::loadASQG` (`createEdgesFromOverlap`: a dovetail overlap becomes a twin edge pair, a containment two pairs and a contained flag, a non-terminal match only marks the contained read, a vertex above `--max-edges` becomes a super repeat and loses its edges, `SGDuplicateVisitor` keeps the shortest edge per neighbour and direction), then optionally `SGIdenticalRemoveVisitor` (a contained vertex with a containment edge to an identical sequence of the same length is deleted without remodelling) and `while (hasContainment) SGContainRemoveVisitor`: for each contained vertex, when the graph is not marked transitive (ASQG `HT`) and not in exact mode, every neighbour edge (shortest first, libstdc++ `std::sort`) is remodelled by `remodelVertexForExcision` - `RemovalAlgorithm::computeRequiredOverlaps` explores the edges of the deleted vertex that leave in the direction opposite to the removed edge (`findPotentialOverlaps`: overlaps `inferTransitiveOverlap` of the two edges, kept when at least `minOverlap` long and the error rate counted on the sequences (`calcErrorRate`, tolerance `0.000001f`) is acceptable, otherwise their neighbours are explored; `removeSubmaximalOverlaps` keeps one overlap per vertex, `std::priority_queue` order as libstdc++) and removes the ones that are transitive through a remaining edge of the neighbour (`eliminateReachableEdges` with `partitionTransitiveOverlaps` and `isOverlapTransitive`) - and the remaining overlaps are added as new edges; then every edge of the vertex and its twin is deleted. The ASQG error rate is a `float` in SGA and is rounded to single precision. Oracle `sga_remodel_oracle.py`: 150 graphs (39 with remodelled edges, 130 with removed contained vertices, 30 with removed identical vertices) identical in the adjacency lists, counters and flags. **Conventions:** vertices are visited in ascending id order (SGA's `SparseHashMap` order is not reproducible), an SGA `assert` failure (invalid coordinate) is an `InvalidOperationException`; quality/trusted flags and the printed statistics are not modelled.
**ASQG text (R7-WP3, F728).** `ParseAsqg` is the record loop of `SGUtil::loadASQG` (record type = first two characters, tab-separated fields, header tags `OL` / `ER` / `CN` / `TE` read as `tag:type:value` by the first two characters of a field, `VT id seq [SS:i:1]`, `ED` + the overlap `id1 id2 s1 e1 l1 s2 e2 l2 isReverse numDiffs` as one space-separated field; header only before the first vertex, vertex only before the first edge, edge only after a vertex; no `TE` tag = transitive edges assumed, with SGA's warning; every case in which SGA prints an error and exits is a `FormatException`). `ProcessSgaAsqg` builds the graph of `ProcessSgaStringGraph` from it (the `CN` tag initialises the containment flag, `SgaGraphOptions.HasContainmentHeader`) and writes the result as `Bigraph::writeASQG` does (header `HT VN:i:1 ER:f: OL:i: CN:i: TE:i:` with C++ float output, `VT` in id order, `ED` per vertex in adjacency order, canonical direction only, a containment once, numDiffs -1). `SgaGraphOptions.ResolveSmallRepeatLength` adds `SGSmallRepeatResolveVisitor` (`--resolve-small`, F729) after the containment rounds. MCP `process_sga_asqg`. Oracle `sga_asqg_oracle.py` (130 graphs, 11 rejected files; 85 with the small-repeat visitor): parsed structures and written text equal. `Bigraph::simplify` is on this model since R8-WP2 (F744, `SgaGraphOptions.Simplify`, `ProcessSgaAsqg(..., simplify)`, MCP `simplify`): `simplify(ED_SENSE)` then `simplify(ED_ANTISENSE)` repeat over the vertices in id order while a vertex with one non-self edge in the direction whose end vertex has one edge back can be merged (`Bigraph::merge`: `Vertex::merge` appends or prepends `Edge::getLabel` of the end vertex, adds its `uint16` coverage, extends the merge edge's match and the twin's to the full length and offsets the sense matches after a prepend; the end vertex's other edges are moved with `Edge::join` (`Match::inverseTranslate`, `flip` for a reverse edge) and `Edge::extend`; the end vertex and the edge pair are deleted; the containment flag must be clear). Oracle `sga_simplify_oracle.py` (140 graphs of the remodel generator, 447 merges in 131 graphs): vertices, sequences, coverages and all edge coordinates equal. **`SGSmoothingVisitor` on the model (R8-WP2, F745).** `SgaGraphOptions.SmoothingRounds` (`sga assemble --bubble`, default off here; implies the first `simplify()`; `while (numSmooth-- > 0) visit`, then a second `simplify()`) runs, per round, the visitor over the model's vertices in id order: the model is mapped to oriented units (sense edges leave the forward node, antisense edges the reverse node, adjacency order kept) and `SmoothVertex` / `FindVariantWalks` / `SearchTree` of the compact graph run on it (one implementation of the SGSearch walk search, the walk-coverage choice and the divergence checks), then `sweepVertices(GC_RED)` deletes the red vertices and their edges on the model; `SgaGraphResult` counts simple (2 walks) and complex bubbles. Thresholds `-d` / `-g` / `--max-indel` default to SGA's `0.05f` / `0.01f` / 20 (see below). Oracle `sga_smooth_oracle.py` (140 graphs of 2-3 haplotypes with SNP / indel variants, both strands; 82 lose a bubble: 67 simple, 15 complex): vertices, sequences, coverages, edges and bubble counts equal. The variant FASTA file of SGA is not written.

Repeats longer than the reads end unitigs (no read-pair resolution). The edge cap is applied to the reduced overlap graph in overlap-list order (SGA applies it to the ASQG file of `sga overlap`, which is already irreducible).

### 6.2 Deviations from SGA
- Bubble thresholds: `assemble.cpp` declares `maxBubbleDivergence = 0.05f` and `maxBubbleGapDivergence = 0.01f` as `double`, i.e. 0.0500000007 and 0.00999999978 (R8-WP2, F745: `StringGraphOptions` defaults were the exact doubles 0.05 / 0.01, which accept a branch with exactly 1 % gap columns that SGA rejects).
- Tip removal follows SGA's default (`MinTipLength` = 300, `assemble.cpp` `trimLengthThreshold`; F341); 0 switches it off (SGA's 300 can also delete short genome-end unitigs, so toy genomes pass 0). Transitive reduction is on by default (SGA: `--transitive-reduction`, off, because `sga overlap` already writes an irreducible graph).
- Vertices are visited in read order (SGA: hash-map order, undefined); the branches of a bubble are ordered by creation in the search tree (SGA: by heap address, undefined; only matters for coverage ties).
- Walk strings are spelled in the oriented frame (SGA reverses the strings of antisense walks); the alignments are the same up to equal-score tie-breaking of the global aligner.
- `includeReverseComplement = false` is a directed variant of SGA's bigraph.
- Ties between equal-length edges are broken by target node (SGA's sort leaves them unspecified).
- Myers 2005 itself is **still not opened** (R4-WP1, retried R10-WP2: academic.oup.com / the OUP PDF answer with a bot challenge, the article is not in PMC/Europe PMC; no author-hosted copy found); the transitive reduction (Algorithm 1, fuzz) is taken from SGA's source, which cites it. **Simpson & Durbin 2012 (PMC3290790) was opened in full in R10-WP2** (`pmc.ncbi.nlm.nih.gov/articles/PMC3290790/`, 174 kB, neutral User-Agent; the earlier "could not be opened" came from the bot-challenged `ncbi.nlm.nih.gov/pmc` host). The article states (and this implementation matches): the string graph = overlap graph minus duplicate and contained reads minus transitive edges (X->Z is transitive when X->Y->Z exists with compatible directions and spells the same string); SP/PP/SS bidirected edges; irreducible edges via the FM-index; unambiguous chains of reads are merged before the final graph is built (a memory optimisation, same result as reducing the full graph); tips = vertices with a connection in one direction only; bubble search = walks from a branching vertex that end at one vertex u and whose inner vertices have no edge outside the walk set, the non-selected walks removed when similar to the selected one within 95 % (= `MaxBubbleDivergence` 0.05). The article does **not** state the tip length 300, rounds, the gap divergence 0.01, the indel limit 20, the walk limits (10 / 5000), `--max-edges` 128, small-repeat resolution, fuzz 10 or the default minimum overlap 45 (benchmarks used tau = 75-77 for specific data sets); these rest on the SGA source alone (Evidence R10-WP2 addendum). Not implemented from the article: the removed-walk sequences are not written out (SGA `-variants.fa`), the `sga filter` read step (duplicate removal is covered by containment; the unique-27-mer filter is not), `sga correct`, and the A-statistic scaffolder (alpha 400, theta = 3 SE).

## References

1. Myers EW. 2005. The fragment assembly string graph. *Bioinformatics* 21(Suppl 2):ii79–ii85. https://doi.org/10.1093/bioinformatics/bti1114
2. Simpson JT, Durbin R. 2012. Efficient de novo assembly of large genomes using compressed data structures. *Genome Res* 22:549–556. https://doi.org/10.1101/gr.126953.111
3. SGA source, https://github.com/jts/sga: `src/StringGraph/SGVisitors.cpp`, `SGSearch.cpp`, `SGA/assemble.cpp` (read 2026-12-03); 2026-12-04 additionally `GraphSearchTree.h`, `SGSearch.h`, `SGAlgorithms.cpp`, `SGUtil.cpp`, `SGWalk.cpp`, `Bigraph/{Bigraph,Vertex,Edge}.cpp`.
