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
