# Evidence: ASSEMBLY-STRINGGRAPH-001 — string-graph assembly (R1-WP19, audit item A1-3)

## Sources actually opened
- SGA (jts/sga, master) raw sources, fetched 2026-12-03 with a neutral User-Agent: `src/StringGraph/SGVisitors.cpp` (`SGTransitiveReductionVisitor::visit`
  lines 46-142: FUZZ = 10, stage 1 `trans_len <= longestLen`, stage 2 `len < FUZZ || j == 0`, decisions recorded on edge colours and applied in
  `postvisit` via `sweepEdges`, twin removed with the edge; `SGTrimVisitor` lines 297-340: remove vertex with no edges, or no edges in one direction, and
  `getSeqLen() < m_minLength`; `SGSmoothingVisitor` lines 527-780), `src/StringGraph/SGSearch.cpp` (`findVariantWalks`, `findCollapsedWalks`: MAX_WALKS 10,
  MAX_DISTANCE 5000, same end orientation, cleanly-removable closure), `src/SGA/assemble.cpp` (order containment → [TR] → simplify → trim rounds → simplify →
  bubble rounds; defaults `-x 10 -l 300 -b 3 -d 0.05 -g 0.01 --max-indel 20`).
- **Not opened:** Myers 2005 (academic.oup.com / PMC / doi.org return an anti-bot page, Europe PMC has no full text) and Simpson & Durbin 2012 (PMC / cshlp blocked).
  The reduction is therefore verified against SGA's code, which implements Myers' Algorithm 1 and cites it. (The brief's citation "Suppl.1 i79" is Suppl 2 ii79-85 per Europe PMC metadata.)

## Numbers
- Oracle `tools/review/oracles/B10/string_graph_oracle.py tr 20261203 1200` (independent Python port; dict adjacency; random bidirected graphs and exact overlap graphs of genome
  reads on both strands, fuzz in {0, 3, 10}): 51 453 edges, 29 353 removed, 834 of 1200 graphs lose at least one edge. C# `TransitiveReduceStringGraph` = oracle in 1200/1200 (edge sets).
- `genome 7 300` (repeat-free 80-200 bp genomes with unique 10-mers on both strands, reads 30-50 bp at step 5-15, random strand, minOverlap 15, identity 1): C# `AssembleStringGraph` = one contig equal
  to the canonical genome in 300/300, `AssembledReads` = read count.
- Hand values: A→B 5, B→C 5, A→C 10, fuzz 0: A→C removed (5 + 5 ≤ 10); A→B 5, A→C 8, B→D 3, B→C 12: nothing removed (5 + 12 > 8, C not shortest edge of B).

## Deviations recorded (R1-WP19; superseded by the R2-WP3 section below except tie order; tip removal is superseded by F341: default 300)
Tip removal opt-in (superseded by F341: default 300 as SGA); only simple (unbranched-chain) bubbles recognised instead of SGA's BFS search tree; SGA's cumulative `gapLength` used as the longest-indel
measure is replaced by the longest single indel run; tie order of equal-length edges fixed by target node. No SGA binary was built or run (not attempted: the oracle is a source transcription).


## R2-WP3 (A19-13, F280-F284): SGA clean-up completed

### Sources opened (raw.githubusercontent.com/jts/sga/master, neutral User-Agent, 2026-12-04)
`src/SGA/assemble.cpp` (pipeline order, defaults), `src/StringGraph/SGVisitors.cpp` (`SGTrimVisitor` 295-340, `SGSmallRepeatResolveVisitor` 372-450,
`SGSuperRepeatVisitor` ~ 520, `SGSmoothingVisitor` 527-785), `src/StringGraph/SGSearch.cpp` (`findVariantWalks`, `findCollapsedWalks`), `src/StringGraph/SGSearch.h`
(`SGDistanceFunction` = `Edge::getSeqLen`), `src/StringGraph/GraphSearchTree.h` (`stepOnce`, `hasSearchConverged`, `buildWalksContainingVertex`), `src/StringGraph/SGAlgorithms.cpp`
(`createEdgesFromOverlap`: `maxEdges`, `setSuperRepeat`), `src/StringGraph/SGUtil.cpp` (`loadASQG`: `SGSuperRepeatVisitor` after loading), `src/Bigraph/Bigraph.cpp` (`simplify`, `merge`,
`sweepVertices`), `src/Bigraph/Vertex.cpp` (`merge`: coverage added; `EdgeLenComp`: edges sorted by `getSeqLen`), `src/Bigraph/Edge.cpp` (`getSeqLen` = unmatched length of the target, `getOverlap`).
Not opened: Myers 2005 / Simpson & Durbin 2012 (unchanged, see above). No SGA binary was built or run.

### Exact semantics implemented
1. **Pipeline order (`assemble.cpp`)**: load (edge cap, super repeats) -> containment removal -> [TR only with `--transitive-reduction`; Seqeron keeps its default TR] -> `simplify()` -> trim rounds
   (`-x 10`, `-l`, each round on the same compacted graph, no re-compaction) -> small-repeat resolution (`-r`, `while(visit)`) -> `simplify()` -> smoothing rounds (`-b 3`) -> `simplify()`.
   The graph visited by trim / small repeats / smoothing is the **compacted** graph (vertex = unitig, coverage = sum, `Vertex::merge`); edge distance = `getSeqLen` = |target unitig| - overlap on the target.
2. **Smoothing (`SGSmoothingVisitor::visit`)**: per vertex and direction with > 1 edge; `return false` if any neighbour is already red; `findVariantWalks(x, dir, 5000, 10)` =
   `findCollapsedWalks(x, dir, 5000, 500)` (BFS `GraphSearchTree`, a step aborts when the tree has > 500 nodes, children beyond 5000 bases are not expanded; after every step
   `hasSearchConverged` = first vertex of the expand queue (not the root) lying on every leaf branch) then `buildWalksContainingVertex` (per leaf the occurrence nearest the leaf; distinct nodes);
   rejected when <= 1 or > 10 walks, the end vertex is entered with different orientations, or the walks are not "cleanly removable" (all edges of X in the direction, of Y on the entry side and
   of every inner vertex lead into the vertex set). Selection: highest sum of inner-vertex coverage (`walkCoverage > selectedCoverage || selectedCoverage == 0`); strings between
   min overlap on X and min overlap on Y; `aln_stdaln` global (BLAST params); fail if any walk has <= 1 edge (degenerate) or percentDiff > `-d`, percentGap > `-g`, `maxGapLength` > `--max-indel`;
   all non-selected walks' inner vertices not on the selected walk turn red and are swept after the round. 2 walks = simple, otherwise complex bubble.
3. **`gapLength` (F281)**: the CIGAR loop does `gapLength += cigarLen; if (gapLength > maxGapLength) maxGapLength = gapLength;` for every I/D operation, so `maxGapLength` is the **total** gap
   length, not the longest run, and `percentGap = gapLength / matchLen` is the same total. The source is unambiguous, so SGA's behaviour is now the default (`CumulativeIndelLength = true`);
   `false` selects the longest single run (the help text of `--max-indel`). In the degenerate (empty interior) case `maxGapLength` stays 0 (kept).
4. **Small repeats (F282, `SGSmallRepeatResolveVisitor`)**: per vertex/direction with 2..10 edges sorted by `getSeqLen`; XY = last edge, skipped if its overlap == the first edge's overlap; YX twin; Y's edges
   on the YX side (<= 10); `y_longest` = longest overlap of those other than YX; delete XY and YX immediately when `y_longest > yx_len` and `x_diff > LEN` and `y_diff > LEN` (strict); repeat rounds
   until no vertex changes. Off unless `-r LEN` > 0.
5. **Edge cap (F283)**: `createEdgesFromOverlap` refuses an edge (and marks both vertices super repeats) when either vertex already has more than `maxEdges` (default 128, counts both directions);
   `loadASQG` then deletes every edge of super repeats (`SGSuperRepeatVisitor`). Seqeron applies it to the transitively reduced graph in overlap-list order (SGA's input ASQG is the irreducible graph of `sga overlap`).

### Oracle numbers (`string_graph_oracle.py cleanup 20261 600`)
Independent Python transcription (own compaction, explicit `GraphSearchTree` with parent pointers / queues, own affine aligner with the same tie order). Corpus: 600 graphs (423 double-stranded;
reads from 1-4 haplotypes with SNPs / 1-3 bp indels, or small repeats of length 9-27, minimum overlap 7-11, transitively reduced; 64 770 oriented nodes, 65 830 edges) with random options
(tip 0/40/100 x rounds 1/3/10, small-repeat 0/1/3/8, max-edges 128/2/3/5, bubble rounds 0/1/3, divergence 0.05/0.2, gap divergence 0.01/0.1/0.3, max indel 20/2/1, cumulative / longest-run,
max walks 10/2/3, max distance 5000/60). Cases with: bubbles 131 (142 collapsed, 26 complex), small-repeat removals 93 (185 edges), tips 159, super repeats 23 (104 reads).
C# `CleanStringGraph` equals the oracle in **600/600** (removed reads, remaining edge set, six counters).

### Remaining deviations
Vertex visit order = read order (SGA: hash-map order, undefined); the order of branches of a bubble = creation order in the search tree (SGA: `std::set` of heap pointers, undefined; only affects ties in coverage);
walk strings are spelled in the oriented frame (SGA reverses antisense walk strings; equal alignment up to equal-score tie-breaking); single-strand mode (`includeReverseComplement = false`) is a directed
variant of the bigraph; tip removal was opt-in here (superseded by F341: default `MinTipLength` 300 as SGA); `--transitive-reduction` is SGA-off by default but kept on here (Seqeron's overlap step does not output an irreducible graph).


## R3-WP2 addendum — F341 (A20-2) — `StringGraphOptions.MinTipLength` default 0 -> 300

SGA `src/SGA/assemble.cpp:73` `static size_t trimLengthThreshold = 300;` (opened, line 137 `SGTrimVisitor trimVisit(opt::trimLengthThreshold)`, option `-l`). 0 = tip removal off. The cleanup oracle corpus `string_graph_cleanup_oracle.jsonl` passes explicit options (`mintip`), unaffected; toy-genome tests select `MinTipLength = 0`.

## R4-WP1 addendum — A21-10: literature check of the SGA-source-derived claims (F150-F152, F280-F284)
Fetched as text with the neutral User-Agent `Seqeron-review/1.0`; nothing was executed.

| Paper | Result |
|---|---|
| Simpson & Durbin 2010, *Efficient construction of an assembly string graph using the FM-index*, Bioinformatics 26:i367 (PMC2881401) | **Opened in full** (Europe PMC `fullTextXML`, 89 kB JATS; sections 1 Introduction, 2 Background incl. 2.3 *Overlap and string graphs*, 3 Methods incl. 3.3 *Detecting irreducible overlaps*, 4 Results, 5 Discussion). |
| Simpson & Durbin 2012, *Efficient de novo assembly of large genomes using compressed data structures*, Genome Res 22:549 (PMC3290790) | **Not opened (body).** Europe PMC `fullTextXML` -> HTTP 500; `pmc.ncbi.nlm.nih.gov` / `ncbi.nlm.nih.gov/pmc` -> bot challenge page; `europepmc.org` PDF render -> bot challenge; E-utilities `efetch db=pmc` -> front matter and abstract only (no `<body>`). Only the abstract was read. |
| Myers 2005, *The fragment assembly string graph*, Bioinformatics 21 Suppl 2:ii79 | **Not opened.** Europe PMC lists it as not in PMC (`inPMC: N`, `isOpenAccess: N`); the Semantic Scholar open-access link (`academic.oup.com/.../bti1114.pdf`) returns a bot challenge (HTTP 403). No challenge was bypassed. |

Verified against the 2010 paper (section in brackets): (1) the string graph is built from the pairwise overlaps by removing transitive edges, and reads that are substrings of other reads are excluded first ("the algorithm assumes no strict substrings", 3.3) - matches `AssembleStringGraph` (containment removal, then dovetail overlap graph, then reduction); (2) irreducible edges are the ones kept after transitive reduction (2.3, 3.3), the edge types B/E of the bigraph correspond to our oriented nodes (2r / 2r+1); (3) the `sga assemble` stage "builds the string graph, performs transitive reduction if necessary, then compacts unambiguous paths and writes contigs" (4 Results) - matches §6.2 (transitive reduction is a separate step, SGA `--transitive-reduction` off because `sga overlap` writes an irreducible graph; unbranched paths become unitigs). No discrepancy found in these points.

NOT verifiable from the opened text, still resting on the SGA source transcriptions already in this Evidence: Myers Algorithm 1 and the fuzz constant (10), the tip threshold 300 / rounds 10, bubble walk limits (10 walks, 5000 distance), the cumulative-gap-length rule, `--max-edges` 128 and small-repeat resolution (the 2010 paper does not contain them: no occurrence of "tip", "bubble", "fuzz" or "variation" in its text). These are recorded as unverified against the papers, not as discrepancies; the 2012 body and Myers 2005 remain to be opened from a host that serves them without a challenge (or by the hand-off container).

## R4-WP2 addendum (2026-12-05): string-graph `AssemblyParameters` defaults = SGA `overlap -m 45 -e 0` (F482)

`AssembleStringGraph` with null `MinOverlap` / `MinIdentity` / `MinContigLength` now resolves to 45 / 1.0 / 0 (SGA `overlap.cpp:64-65,94-95`, `SGACommon.h:31`; `assemble.cpp` has no contig-length filter). Sources and reference numbers: see ASSEMBLY-OLC-001-Evidence.md (R4-WP2 addendum). With `allowIndels` the identity must be lowered explicitly (an exact-identity gapped overlap has no gaps). The old 20 / 0.9 / 100 stay available as explicit values; MCP `assemble_string_graph` forwards omitted values.


## R4-WP9d addendum (2026-12-05) — SGA FM-index overlap step, visitors (F610–F613)

Sources opened as text with the neutral User-Agent `Seqeron-review/1.0` from `raw.githubusercontent.com/jts/sga/master/src/` (nothing executed): `SuffixTools/BWTAlgorithms.h/.cpp` (`initInterval`, `updateInterval`, `updateBothL/R`, `getExtCount`, `findInterval`, `countSequenceOccurrences`, `calculateExactExtensions`),
`SuffixTools/RLBWT.h/.cpp`, `RLUnit.h` (`AlphaCount64::getLessThan`, `hasDNAChar`, `hasUniqueDNAChar`, `complement`; `getOcc`/`getPC`/`getFullOcc` semantics), `BWTInterval.h`, `BWTIntervalCache`, `SBWT`, `SuffixArray.cpp`, `SAReader/SAWriter` (index format),
`Algorithm/OverlapAlgorithm.h/.cpp` (`overlapRead`, `overlapReadExact`, `overlapReadInexact`, `findOverlapBlocksExact`, `findOverlapBlocksInexact`, `calculateSeedParameters`, `createSearchSeeds`, `extendSeedsExactRight`, `extendSeedInexactRight/Left`, `computeIrreducibleBlocks`,
`_processIrreducibleBlocksExactIterative`, `_processIrreducibleBlocksInexact`, `extendActiveBlocksRight`, `isBlockSubstring`, `calculateBlockErrorRate`, `updateOverlapBlockRangesRight`), `Algorithm/OverlapBlock.h/.cpp` (`removeSubMaximalBlocks`, `resolveOverlap`, `partitionBlockList`,
`removeContainmentBlocks`, `getCanonicalExtCount`, `getExtensionBWT`), `Algorithm/SearchSeed.h/.cpp`, `SearchHistory.h/.cpp` (`countDifferences`, `normalize`), `OverlapTools.cpp` (`boundedOverlapDP`, `findBestOverlapByScore`: a DP overlap used by other tools, **not** part of the FM-index overlap step), `ReadCluster.cpp`,
`SGA/overlap.cpp` (options `-e`, `-m`, `-x/--exhaustive`, `--exact`, `-l`, `-s`; `setExactModeOverlap(errorRate <= 0.0001)`; `bIrreducibleOnly = true`), `SGA/index.cpp`, `SGA/assemble.cpp` (the visitor pipeline: `SGGraphStatsVisitor`, `SGContainRemoveVisitor`, `SGTransitiveReductionVisitor`, `SGTrimVisitor`, `SGSmallRepeatResolveVisitor`, `SGSmoothingVisitor`),
`StringGraph/SGVisitors.cpp/.h` (`SGGraphStatsVisitor`, `SGDuplicateVisitor`, `SGIdenticalRemoveVisitor`, `SGContainRemoveVisitor`), `SGUtil.cpp` (`loadASQG`: super-repeat visitor, then `SGDuplicateVisitor`, then stats), `Bigraph/Vertex.cpp` (`markDuplicateEdges`), `SGAlgorithms.cpp` (`remodelVertexForExcision`). Simpson & Durbin 2010 (PMC2881401) was opened in R4-WP1 (see above).

Findings of the source reading:
- `SGPopBubbleVisitor` and `SGErrorCorrectVisitor` do not exist in jts/sga master (a grep over the fetched `src` finds none); the bubble visitor is `SGSmoothingVisitor` (done, F280). `sga correct` (k-mer read correction, `SGA/correct.cpp`) is a separate command; `assemble.cpp` runs only the visitors listed above, so read correction is not part of the assemble pipeline.
- `SGDuplicateVisitor` runs in `SGUtil::loadASQG` (after the super-repeat visitor) and `SGGraphStatsVisitor` prints the stats at load and in `assemble`; `SGIdenticalRemoveVisitor` is commented out of `loadASQG` and not used by `assemble`. `SGContainRemoveVisitor` remodels (`remodelVertexForExcision`) only when the graph is transitively reduced and not in exact mode.
- `-e` is an **error rate** (mismatches per overlap length, tolerance `0.000001f`), not an identity or a count; exact mode is `errorRate <= 0.0001`; the default of `sga overlap` is irreducible-only (`-x` = all overlaps) and the exact irreducible algorithm requires a substring-free set (`sga rmdup`).
- The index is over the reads only; the reverse complement is reached by the four queries (`seq`, `complement(seq)` on the reverse BWT, `reverseComplement(seq)`, `reverse(seq)` on the reverse BWT) with the flags `(queryRev, targetRev, queryComp)` = (F,F,F), (F,T,T), (T,F,T), (T,T,F). The task wording "forward + reverse-complement reads in the index" differs from the source; the implementation follows the source (the edges are the same as an index over both strands).

Implementation (`SequenceAssembler.FmIndex.cs`): `FmBwt` (BWT + checkpointed occurrence counts every 64 rows, `getOcc`/`getFullOcc`/`getPC`, read-of-rank table) built on the shared `ReadSuffixArray` (distinct terminators ordered by read id = SGA's tie-break of equal suffixes); `ReadFmIndex`; the block, seed and history structures
are line-by-line ports. Difference: SGA's index stores a run-length-encoded BWT with sampled counts; here plain arrays (same intervals). Read ids of a block come from the rank of its `$` in the BWT (SGA keeps a `.sai`/suffix-array file for this).

Reference numbers (oracle `sga_fmindex_oracle.py gen 20261205 320`, `brute-check 7 150` and `11 120`): 320 cases (40 index, 80 exact all, 80 exact irreducible, 80 inexact all, 40 inexact irreducible; 4905 edges; 151 cases with a substring read; 17 with aborted searches; 5 with identical pairs) equal in C#. The exact exhaustive search equals the brute-force definition
(longest suffix–prefix overlap per ordered oriented pair) on every substring-free case (`assert` in the generator); on 270 noisy substring-free sets (2204 brute-force overlaps within the error rate) the seeded inexact search misses 0 and reports 0 extra. Differential tests: 2400 random read sets exact FM = suffix-array overlaps (edges, order, positions), 2400 sets containment = `FindContainersExact`, 120 assemblies identical.
Visitors oracle `sga_visitors_oracle.py gen 20261205 400`: statistics (400), duplicate removal (946 edges removed in 209 graphs), contained-vertex removal equal.

Speed (explicit test `Timing_20kReads_100bp`: 20 000 reads x 100 bp sampled from a 100 kb random genome on both strands, 18 147 left after containment removal, `minOverlap` 45, exact, Debug build, one run): suffix array 3 528 ms, FM index 7 622 ms (both 363 468 oriented edges, identical), FM index with the irreducible filter 8 826 ms (36 290 edges). The outputs are identical, so the method is a performance choice and the suffix array (faster here: plain arrays, no run-length BWT, no bit-parallel occurrence tables) stays the default.


## R6-WP2 addendum (F693-F695): SGA `SGContainRemoveVisitor` remodelling and `SGIdenticalRemoveVisitor`

Sources opened as text (curl, `raw.githubusercontent.com/jts/sga/master/src/...`, neutral User-Agent `Seqeron-review/1.0`; nothing compiled or run): `StringGraph/{SGUtil.cpp,SGVisitors.cpp,RemovalAlgorithm.cpp,RemovalAlgorithm.h,CompleteOverlapSet.h/.cpp}`, `SGAlgorithms.cpp/.h` (flattened copies in the scratch area), `Bigraph/{Bigraph.cpp,Bigraph.h,Vertex.cpp,Vertex.h,Edge.cpp,Edge.h,EdgeDesc.cpp,EdgeDesc.h,GraphCommon.h}`, `Util/{Match.cpp,Match.h,SeqCoord.cpp,SeqCoord.h,Util.cpp,Util.h}`, `SQG/{SQG.h,ASQG.h}`, `SGA/assemble.cpp`.

Facts that decide the port: `sga assemble` runs `while (pGraph->hasContainment()) pGraph->visit(containVisit)` on the graph loaded from ASQG; `SGContainRemoveVisitor::visit` remodels every neighbour unless `hasTransitive()` or exact mode (ASQG files from `sga overlap` are transitively reduced, `HT:i:0`, so remodelling is the default path of the real pipeline); the ASQG error rate is an `SQG::FloatTag` (`float`) stored in a `double`; `isErrorRateAcceptable` uses `static double tolerance = 0.000001f`; `EdgeDesc` is ordered by vertex *id string*, direction, complement (so `std::map<EdgeDesc, Overlap>` order is deterministic); `removeSubmaximalOverlaps` and `partitionTransitiveOverlaps` push the map into a `std::priority_queue` ordered by `coord[0].length()` only (ties follow libstdc++'s `push_heap`/`pop_heap`, ported); `sortAdjListByLen` and the neighbour sort of the visitor are `std::sort` (libstdc++ introsort, `IdbaStdSort`); `Vertex::getEdges` preserves the adjacency order; `SGSuperRepeatVisitor` and `SGDuplicateVisitor` run in `loadASQG`; `SGIdenticalRemoveVisitor` and the contain loop are commented out of `loadASQG`.

- **F693 `remodelVertexForExcision` and `RemovalAlgorithm`.** Defect: only the no-remodel branch of `SGContainRemoveVisitor` existed (F612). `ProcessSgaStringGraph` (new `SequenceAssembler.StringGraphRemodel.cs`) transcribes `createEdgesFromOverlap`, `remodelVertexForExcision`, `inferTransitiveOverlap` (`Match::infer`, `expand`, `translate`, `flip`), `isOverlapTransitive`, `calcErrorRate`, `hasTransitiveOverlap`, `overlapToEdgeDesc`, `partitionTransitiveOverlaps`, `removeSubmaximalOverlaps`, `computeRequiredOverlaps` (`findPotentialOverlaps`, `eliminateReachableEdges`, `enqueueEdges`) and the visitor's order (sort by edge length, remodel all neighbours, then delete the edges of the vertex and its twins). Oracle `sga_remodel_oracle.py`: 150 graphs from brute-force overlaps of 14-31 reads (both strands, ER 0 / 0.03 / 0.05 / 0.1, minimum overlap 8-12, duplicated and sub-length reads, SS-flagged reads), dovetail edges transitively reduced with the oracle's own `partitionTransitiveOverlaps` per read (as `sga overlap` writes irreducible edges, duplicates from both sides included), containments, `HT`/exact/`-m`/`--max-edges` variants: 39 graphs with remodelled edges, 130 with removed contained vertices; adjacency lists (end vertex, direction, complement, match coordinate), flags and counters equal.
- **F694 `SGIdenticalRemoveVisitor` and the loader.** `removeIdentical` (opt-in; the visitor is not run by `loadASQG` or `assemble`): a contained vertex with a containment edge to a vertex of the same length and sequence in which it is the contained one (`getContainedIdx() == 0`; mutual containment keeps the lexicographically lower id's counterpart) is deleted without remodelling; 30 oracle graphs with removed identical vertices. The loader (`createEdgesFromOverlap` incl. the two-pair containment edges and the non-terminal-match branch, `--max-edges` super repeats, `SGDuplicateVisitor` with libstdc++ `std::sort` and the colour protocol) is part of the same port: 150 graphs with 0 to several hundred duplicate edges removed.
- **F695 API / MCP.** `ProcessSgaStringGraph(vertices, overlaps, SgaGraphOptions, removeIdentical, removeContained)` -> `SgaGraphResult`; MCP `process_sga_string_graph`. Opt-in new API (the existing `assemble_string_graph` pipeline is unchanged: it removes contained reads before the graph is built).
- **Conventions (not reproducible in the reference):** vertices are visited in ascending id order (`SparseHashMap` order), an SGA `assert` failure (invalid coordinate) is an `InvalidOperationException`, `SeqCoord` validity is asserted in the constructor as in SGA's debug build, quality vectors / trusted flags / printed statistics are not modelled; a mutual-containment tie between ids is `string::operator<` (ordinal).
- **Tests.** `SequenceAssembler_StringGraphRemodel_R6WP2_Tests` (`ProcessSgaStringGraph_MatchesOracle_150Graphs`, `..._Remodel_ReconnectsNeighboursOfARemovedContainedRead`, `..._IdenticalVisitor_RemovesOneOfTwoIdenticalReads`, `..._ArgumentAndDefaults`, `SgaCoordinateAlgebra_InferTransitiveOverlap_ThroughTheGraph`), fuzz `AssemblyR6Wp2FuzzTests.ProcessSgaStringGraph_RandomGraphs_HoldInvariants` (150 random graphs: deterministic, ascending vertices, twin edges paired, no contained vertex left), `IdbaUdSgaToolsTests` (MCP).
- **Exact remainder.** None for the remodel branch; open: `SGSmallRepeatResolveVisitor`/`SGSmoothingVisitor` on the new `ProcessSgaStringGraph` graph (they run in `CleanStringGraph` on the compact graph and are validated there), `Bigraph::simplify` of the new graph model, and ASQG file parsing (the API takes records).

## R7-WP3 (2026-12-05): ASQG text reader and writer on the `ProcessSgaStringGraph` model (F728)

Sources opened (raw.githubusercontent.com jts/sga master, neutral User-Agent, read as text, nothing built or run): `src/StringGraph/SGUtil.cpp` (`loadASQG` record loop, stages, header handling), `src/SQG/ASQG.cpp` + `ASQG.h` (record tags, `HeaderRecord` / `VertexRecord` / `EdgeRecord` `parse` and `write`, `writeFields`), `src/SQG/SQG.h` + `SQG.cpp` (`tokenizeRecord`, `TagValue::fromString` / `toTagString`, type codes), `src/Bigraph/Bigraph.cpp` (`writeASQG`), `src/Bigraph/Edge.cpp` (`getMatch`: twin coordinate, numDiff -1; `getOverlap`), `src/Util/Match.cpp` (`operator<<` / `>>` of Match and Overlap), `src/Util/SeqCoord.cpp` (`operator<<` / `>>`), `src/Util/Util.cpp` (`split`), `src/SGA/assemble.cpp` (`writeASQG` of the output graph).

**F728** `ParseAsqg`, `ProcessSgaAsqg`, `SgaGraphOptions.HasContainmentHeader` (CN tag; the flag then starts as in the header instead of true), MCP `process_sga_asqg`. Findings: (1) the header does not advance the stage, so several `HT` records are accepted until the first vertex and the last tag values win; (2) a missing `TE` tag prints the warning and sets the transitive flag to true (not false); (3) `SQG::TagValue::fromString` checks `tokens[1].size() != 1 && tokens[1][0] != code`, which never rejects a one-character type, so `ER:i:0.1` is read as the float; (4) the edge written for a vertex pair uses `Edge::getMatch`, whose difference count is -1, so a written file never carries the original `numDiffs`; (5) `writeASQG` writes the containment flag at write time (after the containment rounds), and the header always carries `ER` and `OL`; (6) the error rate is written as a C++ float (`%g`, 6 significant digits). Oracle: `sga_asqg_oracle.py` (130 graphs from `sga_remodel_oracle.gen_case` rendered with random tag subsets and processed by that oracle's Graph; 11 files SGA aborts on): C# parse equal on options, vertices, overlaps and warnings; the written ASQG text equal on all 130 (more than 1000 ED records).

**F729** `SGSmallRepeatResolveVisitor` on the `ProcessSgaStringGraph` model: `SgaGraphOptions.ResolveSmallRepeatLength` (`sga assemble --resolve-small`, 0 = off), `ProcessSgaAsqg(..., resolveSmallRepeatLength)`, MCP `process_sga_asqg` `resolveSmallRepeatLength`. Source `SGVisitors.cpp` (`visit`: per direction 2-10 edges, shortest edge X->Y, Y's other edges at most 10, `x_diff` and `y_diff` greater than minDiff, `deleteEdge` of both; `postvisit` `sweepEdges(GC_RED)`; `StringGraph::visit` loop and `assemble.cpp` `while (visit(smallRepeatVisit))`); the adjacency lists are length-sorted first as the transitive-reduction `previsit` (`sortVertexAdjListsByLen`) leaves them. Oracle `sga_asqg_oracle.py` `small_repeat_resolve` (independent, on the sga_remodel_oracle Graph): 85 of the 130 graphs run it with minDiff 1..20, the written graph changes in 15 of them; C# equal. **Not ported (exact remainder):** `SGSmoothingVisitor` (SGVisitors.cpp lines 524-780, `SGSearch::findVariantWalks` / `findCollapsedWalks` walks over the new graph, `SGWalk` sequences, variant output) and `Bigraph::simplify` (`Bigraph::merge`, `Vertex::merge`, `Edge::join` / `extend` on the new model); both exist on the compact graph of `CleanStringGraph`.

