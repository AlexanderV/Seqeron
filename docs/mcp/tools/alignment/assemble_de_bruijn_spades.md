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

**Mismatch correction (default on, `correctMismatches`).** `config.info` has `correct_mismatches true`, so after the simplification of every k the `MismatchCorrection` stage runs: the `KmerMapper` (written only by the bulge-remover glue events: the (k+1)-mers of the glued bulge part are mapped to the aligned (k+1)-mers of the edge it was glued onto, `UniformPositionAligner`, chains normalised to their roots) gives the potential mismatch positions of every edge (differing positions of mapped k-mers that are inside the final graph; ignored when more than a third of the k-mer differs or more than a sixth in the first/last quarter); every read and its reverse complement is mapped by the `BasicSequenceMapper` (edge-index lookup, substitution through the k-mer map, threading along the edge) and, for single-range mappings with at most `k/3` differences, the read nucleotide is counted at the candidate positions; a position `i` in `[k, length)` is substituted by the best other nucleotide when its count exceeds `2 x count(edge nucleotide) + 1` (`MismatchShallNotPass(gp, 2)`, one iteration, positions closer than k+1 to a corrected one are skipped, edges whose ends are conjugate-related are skipped). One edge of each conjugate pair is evaluated (SPAdes: the first in vertex order; here the lower edge id).

**Opt-in topology family (off by default in `simplification.info`):** `topologySimplification` runs, at the head of every post-simplification pass of the last k, `TopologyRemoveErroneousEdges` (tec: length order, bound `k + tec.max_ec_length_coefficient`, unique incoming path >= `uniqueness_length` and a plausible alternative >= `plausibility_length`), `TopologyReliabilityRemoveErroneousEdges` (trec: coverage <= `unreliable_coverage`), `RemoveThorns` (isec: coverage order, `AdditionalMDAThornCondition` + `TopologicalThornCondition` with a path <= `span_distance` from the edge start to the conjugate of its end), `MultiplicityCountingRemoveErroneousEdges` and the topology tip clipper `ttc`. `finalTipClipperCondition` (`final_tc`) and `deadEndCondition` (`dead_end`) take `ConditionParser` strings. `relativeEdgeDisconnector` (`red`) trims the first (k+1)-mer of every edge (both strands, id order) whose start vertex has incoming and outgoing edges covered more than `diff_mult` times its coverage and whose highly covered neighbourhood (`HighCoverageComponentFinder`, at most 500 edges) is at least `edge_sum` long (or, with `redUnconditionalDiffMultiplier` > 1, passes the same test with that multiplier and no size condition). `complexTipClipper` (`complex_tc`) removes, from every source vertex (no incoming edge), the component dominated by it (`DominatedSetFinder`: a vertex joins when all its predecessors are in the set and no edge returns to the source; longest allowed path = the condition's `tc_lb`/`lb`… bound) extended by the outgoing edges of its exit vertices when every edge is at most `complexTipMaxEdgeLength`, the component has more than two vertices and its minimal edge coverage is below `complexTipMaxRelativeCoverage` times the maximal coverage of the edges around it (negative = no coverage test).

**Not modelled:** gap closing, paired-end repeat resolution, the max-flow EC remover `mfec`, the relative-coverage component remover `rcc`, the complex bulge remover `cbr` (off by default), the `nbr`/`rcec_cb`/`mmm` condition tokens, BayesHammer read correction.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Spades.cs#L178](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Spades.cs#L178)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.4)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input sequence reads (non-ACGT read as A, as assemble_de_bruijn). |
| `kSizes` | array<integer> | Yes | Strictly increasing odd k sizes (each >= 3), e.g. [21, 33, 55] (SPAdes -k). |
| `coverageBound` | number | No | Detected erroneous-connection coverage bound (SPAdes 'cb auto' / 'icb auto'); omitted = fitted per k by the k-mer coverage model (0 = model did not run/converge). |
| `meanCoverage` | number | No | Detected mean coverage; the SPAdes init cleaning runs only when >= 10 (init_clean.activation_cov); omitted = the model's mean when it converged, otherwise 0. |
| `careful` | boolean | No | SPAdes --careful configuration (bulge max_relative_coverage 0.5, init cleaning off on the main iteration); default false. (default: false) |
| `minContigLength` | integer | No | Contigs shorter than this are dropped (default 0 = all graph edges, SPAdes simplified_contigs). |
| `parallelBulgeRemover` | boolean | No | br.parallel (default true): buffered ParallelBulgeRemover; false = the sequential BulgeRemover. |
| `bulgeBufferSize` | integer | No | br.buff_size (default 10000): candidate edges per buffer. |
| `bulgeBufferCoverageDifference` | number | No | br.buff_cov_diff (default 2.0): absolute coverage window of a buffer. |
| `bulgeBufferRelativeCoverageDifference` | number | No | br.buff_cov_rel_diff (default 0.2): relative coverage window of a buffer. |
| `disruptSelfConjugateEdges` | boolean | No | SelfConjugateDisruptor of the post simplification (default true = SPAdes). |
| `maxRepeatLength` | integer | No | max_repeat_length (default 8000): induced repeat length above which a self-conjugate edge is cut. |
| `useCoverageThreshold` | boolean | No | kmer_coverage_model.use_coverage_threshold (default false): finally remove the edges of coverage <= trusted_bound. |
| `coverageThreshold` | number | No | kmer_coverage_model.coverage_threshold (default 10; 0 = the model's low threshold when it converged). |
| `relativeCoverageEcRemover` | boolean | No | simp.rcec.enabled (default false): relative-coverage erroneous-connection remover in the post simplification. |
| `relativeCoverageEcMaxLength` | integer | No | simp.rcec.rcec_lb (default 30): maximal edge length of the relative-coverage EC remover. |
| `relativeCoverageEcRatio` | number | No | simp.rcec.rcec_cb (default 0.5): coverage ratio of the relative-coverage EC remover. |
| `earlyTipClipper` | boolean | No | EarlyTipClipperProcessor on the (k+1)-mer extension index before condensing (default false; SPAdes runs it only with gap_closer_enable false). |
| `earlyTipLengthBound` | integer | No | early_tip_clipper.length_bound; omitted = longest read length - k. |
| `bulgeMinIdentity` | number | No | simp.br.min_identity (default 0 = off): a bulge is glued only when 1 - editDistance(bulge, path) / min(length) >= this. |
| `hiddenEcRemover` | boolean | No | simp.her.enabled (default false): HiddenECRemover (flanking coverage) in the post simplification. |
| `hiddenEcUniquenessLength` | integer | No | simp.her.uniqueness_length (default 1500). |
| `hiddenEcUnreliabilityThreshold` | number | No | simp.her.unreliability_threshold (default 4): times the coverage bound. |
| `hiddenEcRelativeThreshold` | number | No | simp.her.relative_threshold (default 5). |
| `finalBulgeRemover` | boolean | No | simp.final_br.enabled (default false): second bulge remover instance in the post simplification. |
| `subspeciesBulgeRemover` | boolean | No | simp.subspecies_br.enabled (default false): third bulge remover instance in the post simplification. |
| `lowCoverageEdgeRemover` | boolean | No | simp.lcer.lcer_enabled (default false): remove edges of coverage <= lowCoverageEdgeThreshold * (RL - k) / RL in the post simplification loop. |
| `lowCoverageEdgeThreshold` | number | No | simp.lcer.lcer_coverage_threshold (default 0). |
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
| `relativeEdgeDisconnector` | boolean | No | red.enabled (default false): RelativelyLowCoverageDisconnector in the post simplification (trims the first (k+1)-mer of edges whose start vertex has highly covered edges on both sides). |
| `redDiffMultiplier` | number | No | red.diff_mult (default 20; must be > 1). |
| `redEdgeSum` | integer | No | red.edge_sum (default 10000): minimal total length of the highly covered neighbourhood. |
| `redUnconditionalDiffMultiplier` | number | No | red.unconditional_diff_mult (default 0 = off; otherwise > 1). |
| `complexTipClipper` | boolean | No | complex_tc.enabled (default false): ComplexTipClipper (components dominated by a source vertex, DominatedSetFinder) in the post simplification. |
| `complexTipMaxRelativeCoverage` | number | No | complex_tc.max_relative_coverage (default -1 = no relative coverage test). |
| `complexTipMaxEdgeLength` | integer | No | complex_tc.max_edge_len (default 100). |
| `complexTipCondition` | string | No | complex_tc.condition (default '{ tc_lb 3.5 }'): only the largest length bound of the parsed condition (longest tip path) is used. |

## Output Schema

Same as `assemble_de_bruijn`: `contigs`, `totalReads`, `assembledReads`, `n50`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: kSizes is null |
| — | ArgumentOutOfRangeException: no k size, an even or < 3 k, sizes not strictly increasing, negative bound/length |

## Examples

300-base random genome, 50-base reads every 5 bases, `kSizes = [15, 23]`: one contig equal to the genome (test `AssembleDeBruijnSpades_ErrorFreeReads_ReconstructGenome`).
