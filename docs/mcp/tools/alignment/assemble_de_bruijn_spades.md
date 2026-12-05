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

**Not modelled:** gap closing, mismatch correction, paired-end repeat resolution, the topology / reliability / thorn / multiplicity / max-flow EC removers and the topology tip clipper, the relative-coverage component remover, the relative disconnector, the complex tip/bulge removers (all off by default), BayesHammer read correction.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Spades.cs#L135](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Spades.cs#L135)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.4)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input reads (non-ACGT read as A). |
| `kSizes` | array<integer> | Yes | Strictly increasing odd k sizes, each >= 3. |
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
| `earlyTipClipper` | boolean | No | `EarlyTipClipperProcessor` before condensing (default false). |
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

## Output Schema

Same as `assemble_de_bruijn`: `contigs`, `totalReads`, `assembledReads`, `n50`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: kSizes is null |
| — | ArgumentOutOfRangeException: no k size, an even or < 3 k, sizes not strictly increasing, negative bound/length |

## Examples

300-base random genome, 50-base reads every 5 bases, `kSizes = [15, 23]`: one contig equal to the genome (test `AssembleDeBruijnSpades_ErrorFreeReads_ReconstructGenome`).
