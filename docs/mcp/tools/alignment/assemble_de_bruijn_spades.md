# assemble_de_bruijn_spades

SPAdes-style iterative multi-k de Bruijn assembly with the SPAdes graph-simplification defaults (Bankevich et al. 2012, J Comput Biol 19:455).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_de_bruijn_spades` |
| **Method ID** | `SequenceAssembler.AssembleDeBruijnSpades` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

For every odd k the compressed double-stranded de Bruijn graph of the (k+1)-mers of the reads is built; from the second k on the previous iteration's contigs are added as *trusted contigs* (their (k+1)-mers are in the graph but add no coverage, `construction.cpp`; `spades_iteration_stage.py` feeds `K<prev>/simplified_contigs`). Per k the **k-mer coverage model** (`GenomicInfoFiller`: EM fit of the (k+1)-mer coverage histogram, NLopt Nelder-Mead M step; see `fit_spades_coverage_model`) gives the erroneous-connection bound `cb auto`/`icb auto` and, when it converged, the mean coverage; `coverageBound` / `meanCoverage` override it (0 = "model did not converge"). Each graph is simplified with the `simplification.info` defaults: 10 iterative-threshold cycles (progress `(i+1)/10`) and a looped run (at most 10 passes while anything triggers) of the tip clipper `{ tc_lb 3.5, cb 1000000, rctc 2.0 } { tc_lb 10, cb auto }`, the bulge remover (`max_bulge_length_coefficient` 3, `max_additive_length_coefficient` 100, `max_coverage` 1000, `max_relative_coverage` 1.1, `max_delta` 3, `max_relative_delta` 0.1, `max_number_edges` 1000, `dijkstra_vertex_limit` 3000; `br.parallel true` = the buffered `ParallelBulgeRemover`, `parallelBulgeRemover=false` the sequential `BulgeRemover`) and the erroneous-connection remover `{ to_ec_lb 5, icb auto }`; init cleaning (self-conjugate, tip `{ tc_lb 3.5, cb auto }`, ec `{ ec_lb 10, cb 2.0 }`, isolated edges) runs when the mean coverage `>= 10`; `PostSimplification` follows: the looped tip clipper + bulge remover (two primary openings, at most 10 passes), the optional relative-coverage EC remover (`rcec`), the `SelfConjugateDisruptor` (`max_repeat_length` 8000), the isolated-edge remover (`length <= max(readLength, 150)`) and, with `useCoverageThreshold`, the removal of all edges of coverage `<= trusted_bound`. `earlyTipClipper` runs the `EarlyTipClipperProcessor` on the extension index before condensing (SPAdes does so only with `gap_closer_enable false`). The contigs are the edges of the simplified graph of the last k (SPAdes `simplified_contigs`).

`hiddenEcRemover` adds the `HiddenECRemover` (vertex with one incoming and two conjugate outgoing edges, decided by the flanking coverage of the first 55 (k+1)-mers; off by default).

**Mismatch correction (default on, `correctMismatches`).** `config.info` has `correct_mismatches true`, so after the simplification of the last k (`spades.py` turns `correct_mismatches` off for every non-final k; `driverIterationSettings`, default true) the `MismatchCorrection` stage runs: the `KmerMapper` (written only by the bulge-remover glue events: the (k+1)-mers of the glued bulge part are mapped to the aligned (k+1)-mers of the edge it was glued onto, `UniformPositionAligner`, chains normalised to their roots) gives the potential mismatch positions of every edge (differing positions of mapped k-mers that are inside the final graph; ignored when more than a third of the k-mer differs or more than a sixth in the first/last quarter); every read and its reverse complement is mapped by the `BasicSequenceMapper` (edge-index lookup, substitution through the k-mer map, threading along the edge) and, for single-range mappings with at most `k/3` differences, the read nucleotide is counted at the candidate positions; a position `i` in `[k, length)` is substituted by the best other nucleotide when its count exceeds `2 x count(edge nucleotide) + 1` (`MismatchShallNotPass(gp, 2)`, one iteration, positions closer than k+1 to a corrected one are skipped, edges whose ends are conjugate-related are skipped). One edge of each conjugate pair is evaluated (SPAdes: the first in vertex order; here the lower edge id).

**Opt-in topology family (off by default in `simplification.info`):** `topologySimplification` runs, at the head of every post-simplification pass of the last k, `TopologyRemoveErroneousEdges` (tec: length order, bound `k + tec.max_ec_length_coefficient`, unique incoming path >= `uniqueness_length` and a plausible alternative >= `plausibility_length`), `TopologyReliabilityRemoveErroneousEdges` (trec: coverage <= `unreliable_coverage`), `RemoveThorns` (isec: coverage order, `AdditionalMDAThornCondition` + `TopologicalThornCondition` with a path <= `span_distance` from the edge start to the conjugate of its end), `MultiplicityCountingRemoveErroneousEdges` and the topology tip clipper `ttc`. `finalTipClipperCondition` (`final_tc`) and `deadEndCondition` (`dead_end`) take `ConditionParser` strings. `relativeEdgeDisconnector` (`red`) trims the first (k+1)-mer of every edge (both strands, id order) whose start vertex has incoming and outgoing edges covered more than `diff_mult` times its coverage and whose highly covered neighbourhood (`HighCoverageComponentFinder`, at most 500 edges) is at least `edge_sum` long (or, with `redUnconditionalDiffMultiplier` > 1, passes the same test with that multiplier and no size condition). `complexTipClipper` (`complex_tc`) removes, from every source vertex (no incoming edge), the component dominated by it (`DominatedSetFinder`: a vertex joins when all its predecessors are in the set and no edge returns to the source; longest allowed path = the condition's `tc_lb`/`lb`… bound) extended by the outgoing edges of its exit vertices when every edge is at most `complexTipMaxEdgeLength`, the component has more than two vertices and its minimal edge coverage is below `complexTipMaxRelativeCoverage` times the maximal coverage of the edges around it (negative = no coverage test).

**Opt-in max-flow EC remover, relative-coverage component remover and complex bulge remover (R7-WP1; all `enabled false` in `simplification.info`):** `maxFlowEcRemover` (`mfec`, needs `topologySimplification`) is the last member of the topology block of the last k: the vertices connected by edges of length <= `mfecUniquenessLength` form a component, a flow network (inner short edges capacity 10000, a unit source at the end of every plausible/unique incoming edge, a unit sink at the start of every plausible/unique outgoing edge) is saturated by BFS augmenting paths and the short suspicious edges (length <= k + `mfecMaxEcLengthCoefficient`, not tips) whose end vertices lie in different strongly connected components of the residual graph are deleted (only when every source and sink is saturated); it needs `mfecUniquenessLength >= mfecPlausibilityLength > k + mfecMaxEcLengthCoefficient` (the constructor `VERIFY`s). `relativeCoverageComponentRemover` (`rcc`, after `rcec`, before `red`) grows a component from every edge whose start vertex has highly covered (flanking coverage > `rccCoverageGap` x local coverage) edges on both sides, stops at vertices where the outer edges are again highly covered, and removes the whole component when it is short (`readLength x rccMaxLengthCoefficient`, with dead ends `rccMaxLengthWithTipsCoefficient`), has at most `rccMaxVertexCount` inner vertices, its longest connecting path is shorter than k + `rccMaxEcLengthCoefficient` and no edge is covered above `coverage bound x rccMaxCoverageCoefficient`. `complexBulgeRemover` (`cbr`, after the complex tip clipper, before the tip clipper) finds from a start vertex the dominated set up to `k x cbrMaxRelativeLength`, closes it into a localized component (several paths to <= 32 exits, path-length spread <= `cbrMaxLengthDifference`), colours the vertices by the exits reachable from them, picks the skeleton tree of the best covered consistent alternatives, splits every edge at the level heights and glues each edge onto the tree edge of its colour. Invalid parameters of the reference `VERIFY`s are reported as `ArgumentOutOfRangeException` (`rccCoverageGap` <= 1, `rccMaxLengthWithTipsCoefficient` below `rccMaxLengthCoefficient`, the `mfec` length order).

**Edge numbering (`kmerIndexEdgeOrder`, default `true`; `false` = the earlier port numbering, the pairs by sorted sequence).** `spades-core` numbers the initial edges `3 + 2*i` (`FastGraphFromSequencesConstructor::CollectLinkRecords`), `i` the position of the path in the list `UnbranchingPathExtractor` builds by iterating the k-mer index: the extension index is a `KeyIteratingMap`, so the iteration is the merged final k-mer file, i.e. segment `0..S-1` (`S = 10 * threads`; the segment of a k-mer is `multiply_high_u64(XXH3_64bits(packed words), S)`), inside a segment the canonical k-mers ascending by their packed 64-bit words (nucleotide `i` in bits `2*(i%32)` of word `i/32`, A=0 C=1 G=2 T=3); the outgoing edges of the stored k-mer come first, then those of its reverse complement; a path is kept when `!(s < !s)` (the larger strand is the first edge of the pair), perfect loops follow (cut at their first k-mer in index order, larger strand). New edges take the first free id at or after the last allocated one (`ReclaimingIdDistributor`: freed ids are reused, the map is doubled when full). The same order drives the `EarlyTipClipperProcessor`. The ids decide the (coverage, id) order of equal-coverage tips: real `before_rr.fasta` equals the result on 80/80 generated assemblies (the sorted numbering 77/80), 59/60 on a second set (54/60) and 8/8 circular genomes (0/8). BooPHF (the minimal perfect hash) only maps k-mers to array slots and never decides the order.

**Read correction:** `bayesHammer` (default `false` = the `spades-core` stage, `spades.py --only-assembler`; `spades.py` itself runs BayesHammer by default) corrects the reads with `correct_reads_bayes_hammer` (qualities, Phred offset) before the assembly. **Paired-end library and gap closing (R9-WP3, F780-F789):** `pairedInsertSize` (+ `pairedInsertSizeDeviation`, `pairedOrientation`, `pairedReadIndices`) declares a paired-end library over the reads; the SPAdes `GapClosing` stage (`projects/spades/gap_closer.cpp`) then runs as `early_gapcloser` before the initial cleaning (`gapCloserBeforeRawSimplify`, default) or between initial cleaning and simplification (`gapCloserBeforeSimplify`) and as `late_gapcloser` after the simplification (`gapCloserAfterSimplify`), for the last k and for every k >= 55 (`spades.py` sets `gap_closer_enable = last_one or K >= 55` per iteration, `spades_iteration_stage.py`, `options_storage.GAP_CLOSER_ENABLE_MIN_K`; `driverIterationSettings` false = every k, the earlier behaviour). Dead-end tips are found with their neighbourhood (`gapCloserMaxDistToTip`), the mates are mapped onto the neighbourhood edges, pairs `(tip, tip)` with at least `gapCloserWeightThreshold` read pairs are joined when the last `k - gap` bases of one tip equal the first bases of the other (gap 1..k - `gapCloserMinimalIntersection`, exact match only, low-complexity overlaps rejected, a tip is not joined to itself or its conjugate unless `avoidRcConnections` is false). While the gap closer is enabled the early tip clipper stays off (`construction.cpp`). Without `pairedInsertSize` the stage is skipped as in SPAdes. **Several libraries (R10-WP13, F925):** `additionalLibraries` (`--pe2`, `--pe3`, ...: `{insertSize, insertSizeDeviation?, orientation?, readIndices?}`) make `GapClosing::run` loop over the libraries in order, clearing the tip paired index per library and closing the gaps after each; real spades 3.15.5 `before_rr.fasta` equals the result on the corpus rows with one and two libraries. **BayesHammer with a library (F927):** with `bayesHammer` the mates of the library are corrected (hammer corrects a pair file as one unit: both mates survive as a pair, a mate whose partner is dropped becomes a single read) and the surviving pairs are forwarded to the assembly; `pairedReadIndices` must not use a read twice then. **PairInfoCount (F920-F924):** the insert size estimation and raw paired index of the final graph are the tool `estimate_spades_pair_info`. **DistanceEstimation (R13-WP1, F1000-F1019):** the clustered and scaffolding paired indices (graph distances, weight filter, `PairInfoImprover`, smoothing estimator) are the tool `estimate_spades_distances`; the repeat resolution that follows it (`PathExtend`) is not modelled, so the final `contigs.fasta` of a paired run can differ from this tool's `before_rr.fasta`-equal contigs where repeats are resolved.

**Real-binary equality:** `before_rr.fasta` of `spades.py --only-assembler` 3.15.5 equals this tool on 8/8 generated cases (F870); the final `contigs.fasta` / `scaffolds.fasta` equal the opt-in chain `estimate_spades_pair_info` -> `estimate_spades_distances` -> `estimate_spades_paths` (33/33 PathExtend rows, F1225).

**Not modelled here:** `DistanceEstimation` (clustered paired index; opt-in tool `estimate_spades_distances`), repeat resolution (`PathExtend`, opt-in tool `estimate_spades_paths`; this tool returns `before_rr.fasta`, so `contigs.fasta` of a paired run differs from the result where repeats are resolved; `before_rr.fasta` is equal), the `prelim_gapcloser` of `two_step_rr` (metaSPAdes only; the preliminary simplification it follows is not modelled), the `nbr`/`rcec_cb`/`mmm` condition tokens, the `a-domain` restricted edge set that `cbr` and `br` receive only from the metagenomic `SmartEdgeSet` graph-pack member (absent in the isolate pipeline).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Spades.cs#L257](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Spades.cs#L257)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.4)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input reads (non-ACGT read as A). |
| `kSizes` | array<integer> | No | Strictly increasing odd k sizes, each >= 3. Omitted or null = `-k auto`, the default of `spades.py`: 21,33,55; 21,33,55,77 for reads of at least 150 bases; 21,33,55,77,99,127 for at least 250 bases (the read length is the longest of the first 10,000 reads of each file; `mode: sc` keeps 21,33,55), without the k that are not smaller than the read length. |
| `coverageBound` | number | No | Detected erroneous-connection coverage bound (`cb auto`/`icb auto`); omitted = fitted per k by the k-mer coverage model (0 = model did not run/converge). |
| `meanCoverage` | number | No | Detected mean coverage; init cleaning runs only when >= 10; omitted = the model's mean when it converged, otherwise 0. |
| `careful` | boolean | No | SPAdes `--careful` configuration: bulge `max_relative_coverage` 0.5 (default false). |
| `minContigLength` | integer | No | Contigs shorter than this are dropped (default 0). |
| `parallelBulgeRemover` | boolean | No | `br.parallel` (default true): buffered `ParallelBulgeRemover`; false = sequential `BulgeRemover`. |
| `bulgeBufferSize` | integer | No | `br.buff_size` (default 10000). |
| `bulgeBufferCoverageDifference` | number | No | `br.buff_cov_diff` (default 2.0). |
| `bulgeBufferRelativeCoverageDifference` | number | No | `br.buff_cov_rel_diff` (default 0.2). |
| `disruptSelfConjugateEdges` | boolean | No | `SelfConjugateDisruptor` of the post simplification (default true). |
| `maxRepeatLength` | integer | No | `max_repeat_length` (default 8000): induced repeat length above which a self-conjugate edge is cut. |
| `useCoverageThreshold` | boolean | No | `kmer_coverage_model.use_coverage_threshold` (default false): remove edges of coverage <= `trusted_bound` at the end. |
| `coverageThreshold` | number | No | `kmer_coverage_model.coverage_threshold` (default 10; 0 = the model's low threshold when converged). |
| `relativeCoverageEcRemover` | boolean | No | `simp.rcec.enabled` (default false). |
| `relativeCoverageEcMaxLength` | integer | No | `simp.rcec.rcec_lb` (default 30). |
| `relativeCoverageEcRatio` | number | No | `simp.rcec.rcec_cb` (default 0.5). |
| `earlyTipClipper` | boolean | No | `EarlyTipClipperProcessor` before condensing (default true: built for every k with `gap_closer_enable` false, i.e. all but the last k and k < 55, with or without a paired library). |
| `earlyTipLengthBound` | integer | No | `early_tip_clipper.length_bound`; omitted = longest read length - k. |
| `bulgeMinIdentity` | number | No | `simp.br.min_identity` (default 0 = off): a bulge is glued only when `1 - editDistance(bulge, path) / min(length)` >= this. |
| `hiddenEcRemover` | boolean | No | `simp.her.enabled` (default false): `HiddenECRemover` (flanking coverage) in the post simplification. |
| `hiddenEcUniquenessLength` | integer | No | `simp.her.uniqueness_length` (default 1500). |
| `hiddenEcUnreliabilityThreshold` | number | No | `simp.her.unreliability_threshold` (default 4): times the coverage bound. |
| `hiddenEcRelativeThreshold` | number | No | `simp.her.relative_threshold` (default 5). |
| `finalBulgeRemover` | boolean | No | `simp.final_br.enabled` (default false): second bulge remover instance (default `br` parameters) in the post simplification. |
| `subspeciesBulgeRemover` | boolean | No | `simp.subspecies_br.enabled` (default false): third bulge remover instance in the post simplification. |
| `lowCoverageEdgeRemover` | boolean | No | `simp.lcer.lcer_enabled` (default false): remove edges of coverage <= `lowCoverageEdgeThreshold * (RL - k) / RL` in the post simplification loop. |
| `lowCoverageEdgeThreshold` | number | No | `simp.lcer.lcer_coverage_threshold` (default 0). |
| `correctMismatches` | boolean | No | correct_mismatches (default true = SPAdes config.info): the MismatchCorrection stage after every k iteration; false = off. |
| `topologySimplification` | boolean | No | topology_simplif_enabled (default false): tec / trec / thorn / multiplicity-counting removers and the topology tip clipper in the post simplification of the last k. |
| `tecMaxEcLengthCoefficient` | integer | No | tec.max_ec_length_coefficient (default 55; max EC length = k + value). |
| `tecUniquenessLength` | integer | No | tec.uniqueness_length (default 1500). |
| `tecPlausibilityLength` | integer | No | tec.plausibility_length (default 200). |
| `trecMaxEcLengthCoefficient` | integer | No | trec.max_ec_length_coefficient (default 100). |
| `trecUniquenessLength` | integer | No | trec.uniqueness_length (default 1500). |
| `trecUnreliableCoverage` | number | No | trec.unreliable_coverage (default 2.5). |
| `isecMaxEcLengthCoefficient` | integer | No | isec.max_ec_length_coefficient (default 100). |
| `isecUniquenessLength` | integer | No | isec.uniqueness_length (default 1500). |
| `isecSpanDistance` | integer | No | isec.span_distance (default 15000). |
| `ttcLengthCoefficient` | number | No | ttc.length_coeff (default 3.5). |
| `ttcPlausibilityLength` | integer | No | ttc.plausibility_length (default 250). |
| `ttcUniquenessLength` | integer | No | ttc.uniqueness_length (default 1500). |
| `finalTipClipperCondition` | string | No | final_tc.condition (default empty = none): ConditionParser string, e.g. '{ tc_lb 3.5, cb auto }' (tokens tc_lb rlmk rl to_ec_lb ec_lb lb cb icb rctc disabled, optional 'loop N'). |
| `deadEndCondition` | string | No | dead_end.condition (default empty = dead_end.enabled false): ConditionParser string of the dead-end clipper inside the simplification cycle. |
| `relativeEdgeDisconnector` | boolean | No | `red.enabled` (default false): RelativelyLowCoverageDisconnector in the post simplification (trims the first (k+1)-mer of edges whose start vertex has highly covered edges on both sides). |
| `redDiffMultiplier` | number | No | `red.diff_mult` (default 20; must be > 1). |
| `redEdgeSum` | integer | No | `red.edge_sum` (default 10000): minimal total length of the highly covered neighbourhood. |
| `redUnconditionalDiffMultiplier` | number | No | `red.unconditional_diff_mult` (default 0 = off; otherwise > 1). |
| `complexTipClipper` | boolean | No | `complex_tc.enabled` (default false): ComplexTipClipper (components dominated by a source vertex, DominatedSetFinder) in the post simplification. |
| `complexTipMaxRelativeCoverage` | number | No | `complex_tc.max_relative_coverage` (default -1 = no relative coverage test). |
| `complexTipMaxEdgeLength` | integer | No | `complex_tc.max_edge_len` (default 100). |
| `complexTipCondition` | string | No | `complex_tc.condition` (default `{ tc_lb 3.5 }`): only the largest length bound of the parsed condition (longest tip path) is used. |
| `maxFlowEcRemover` | boolean | No | `mfec.enabled` (default false; needs `topologySimplification`): MaxFlowECRemover in the topology block of the last k. |
| `mfecMaxEcLengthCoefficient` | integer | No | `mfec.max_ec_length_coefficient` (default 30; max EC length = k + value). |
| `mfecUniquenessLength` | integer | No | `mfec.uniqueness_length` (default 1500; must be >= plausibility length). |
| `mfecPlausibilityLength` | integer | No | `mfec.plausibility_length` (default 200; must exceed k + max_ec_length_coefficient of the last k). |
| `relativeCoverageComponentRemover` | boolean | No | `rcc.enabled` (default false): RelativeCoverageComponentRemover in the post simplification (after rcec, before red). |
| `rccCoverageGap` | number | No | `rcc.coverage_gap` (default 5; must be > 1). |
| `rccMaxLengthCoefficient` | number | No | `rcc.max_length_coeff` (default 2.0): component length bound = read length x value. |
| `rccMaxLengthWithTipsCoefficient` | number | No | `rcc.max_length_with_tips_coeff` (default 3.0; not below max_length_coeff). |
| `rccMaxVertexCount` | integer | No | `rcc.max_vertex_cnt` (default 30). |
| `rccMaxEcLengthCoefficient` | integer | No | `rcc.max_ec_length_coefficient` (default 30): the longest connecting path must be shorter than k + value. |
| `rccMaxCoverageCoefficient` | number | No | `rcc.max_coverage_coeff` (default 2.0; negative = unbounded): no edge may be covered more than the coverage bound times this. |
| `complexBulgeRemover` | boolean | No | `cbr.enabled` (default false): ComplexBulgeRemover in the post simplification (after the complex tip clipper, before the tip clipper). |
| `cbrMaxRelativeLength` | number | No | `cbr.max_relative_length` (default 5): the component is searched up to k x value. |
| `cbrMaxLengthDifference` | integer | No | `cbr.max_length_difference` (default 5): maximal spread of the path lengths to an exit. |
| `bayesHammer` | boolean | No | Run BayesHammer (`correct_reads_bayes_hammer`) before the assembly (default false). |
| `qualities` | array<string\|null> | No | Phred quality strings, one per read (`bayesHammer` only; omitted = constant 40). |
| `qualityOffset` | integer | No | Phred offset of `qualities` (33 or 64; omitted = determined as hammer does). |
| `pairedInsertSize` | number | No | Paired-end library over the reads (SPAdes library insert size, > 0): the reads are consecutive mates (read 2i, read 2i + 1) unless `pairedReadIndices` is given. Omitted = no paired library, the SPAdes GapClosing stage skips itself. With `bayesHammer` the corrected pairs are assembled (see Description). |
| `pairedInsertSizeDeviation` | number | No | Library insert size deviation (>= 0, default 0); not used by the gap closer. |
| `pairedOrientation` | string | No | Library orientation `fr` (default, second mate reverse-complemented), `rf`, `ff` or `rr` (io::LibraryOrientation). |
| `pairedReadIndices` | array<integer> | No | Explicit mate indices into `reads`, flat [mate1, mate2, ...] (even length); omitted = consecutive mates. |
| `gapCloserEnabled` | boolean | No | `gap_closer_enable` (default true): with a paired library the early/late gap closer runs; with the per-k driver settings it is true for the last k and k >= 55 only, and where it is true `earlyTipClipper` does not run (construction.cpp). |
| `gapCloserMinimalIntersection` | integer | No | `gap_closer.minimal_intersection` (default 10; must be below every k). |
| `gapCloserWeightThreshold` | number | No | `gap_closer.weight_threshold` (default 2.0): minimal number of read pairs between two tips. |
| `gapCloserMaxDistToTip` | integer | No | `gap_closer.max_dist_to_tip` (default 5000): depth of the tip neighbourhood. |
| `avoidRcConnections` | boolean | No | `avoid_rc_connections` (default true): a tip is not joined to itself or its own conjugate. |
| `gapCloserBeforeRawSimplify` | boolean | No | `gap_closer.before_raw_simplify` (default true): early_gapcloser before the initial cleaning; exclusive with `gapCloserBeforeSimplify`. |
| `gapCloserBeforeSimplify` | boolean | No | `gap_closer.before_simplify` (default false): early_gapcloser between the initial cleaning and the simplification cycle. |
| `gapCloserAfterSimplify` | boolean | No | `gap_closer.after_simplify` (default true): late_gapcloser after the simplification cycle. |
| `additionalLibraries` | array<object> | No | Further paired-end libraries `{insertSize, insertSizeDeviation?, orientation? (fr\|rf\|ff\|rr), readIndices?}` (`--pe2`, `--pe3`, ...); the gap closer runs once per library in order. Needs `pairedInsertSize`; not combinable with `bayesHammer`. |
| `driverIterationSettings` | boolean | No | `spades.py` per-k configuration (default true): `gap_closer_enable` only for the last k and k >= 55, `correct_mismatches` only for the last k; false = every k alike. |
| `kmerIndexEdgeOrder` | boolean | No | Number the initial edges like `spades-core` 3.15.5 (default true): id `2*i`, `i` = position in the list built by iterating the k-mer index (segment `XXH3_64bits(packed words) * segments >> 64`, inside a segment ascending by the packed words), the larger strand of every pair first, perfect loops last; the (coverage, id) tie order of the tip clipper then matches the real binary. false = the earlier port numbering (pairs by sorted sequence). |
| `kmerIndexSegments` | integer | No | Number of k-mer index segments used with `kmerIndexEdgeOrder` (default 10 = 10 x threads of `spades -t 1`; 160 for the default 16 threads). |
| `mode` | string | No | spades.py assembly mode: `default` (omitted), `sc` (`--sc`, MDA single-cell data: `mda_mode.info` simplification, pair-info and path-extension parameters; the default k list stays 21,33,55; with `careful` the `careful_mda_mode.info` layer) or `isolate` (`--isolate`: `isolate_mode.info` = `careful_mode.info`, `careful: true` is rejected like `spades.py`, no BayesHammer). The preset switches are added to the explicit parameters (a flag is OR-ed, a parameter still at its SPAdes default takes the preset value). |
| `coverageCutoff` | string | No | spades.py `--cov-cutoff`: `off` (default, omitted), `auto` (the low threshold of the k-mer coverage model) or a positive coverage value; overrides `useCoverageThreshold` / `coverageThreshold`. |

## Output Schema

Same as `assemble_de_bruijn`: `contigs`, `totalReads`, `assembledReads`, `n50`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| — | ArgumentOutOfRangeException: `kSizes` omitted and the reads are 21 bases or shorter (no k of `-k auto` is left); ArgumentException: unknown `mode`, `coverageCutoff` other than `off` / `auto` / a positive number, `careful: true` with `mode: isolate` (as `spades.py`) |
| — | ArgumentOutOfRangeException: no k size, an even or < 3 k, sizes not strictly increasing, negative bound/length |

## Examples

300-base random genome, 50-base reads every 5 bases, `kSizes = [15, 23]`: one contig equal to the genome (test `AssembleDeBruijnSpades_ErrorFreeReads_ReconstructGenome`).
