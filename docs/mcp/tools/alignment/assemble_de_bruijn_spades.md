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

For every odd k the compressed double-stranded de Bruijn graph of the (k+1)-mers of the reads is built; from the second k on the previous iteration's contigs are added as *trusted contigs* (their (k+1)-mers are in the graph but add no coverage, `construction.cpp`; `spades_iteration_stage.py` feeds `K<prev>/simplified_contigs`). Each graph is simplified with the `simplification.info` defaults: 10 iterative-threshold cycles (progress `(i+1)/10`) and a looped run (at most 10 passes while anything triggers) of the tip clipper `{ tc_lb 3.5, cb 1000000, rctc 2.0 } { tc_lb 10, cb auto }`, the bulge remover (`max_bulge_length_coefficient` 3, `max_additive_length_coefficient` 100, `max_coverage` 1000, `max_relative_coverage` 1.1, `max_delta` 3, `max_relative_delta` 0.1, `max_number_edges` 1000, `dijkstra_vertex_limit` 3000) and the erroneous-connection remover `{ to_ec_lb 5, icb auto }`; init cleaning (self-conjugate, tip `{ tc_lb 3.5, cb auto }`, ec `{ ec_lb 10, cb 2.0 }`, isolated edges) runs when `meanCoverage >= 10`; the isolated-edge remover (`length <= max(readLength, 150)`) closes the post-simplification. The contigs are the edges of the simplified graph of the last k (SPAdes `simplified_contigs`).

`coverageBound` and `meanCoverage` stand for the detected values of SPAdes' k-mer coverage model (`GenomicInfoFiller`), which is not ported (0 = model did not converge, as in SPAdes). **Not modelled:** the k-mer coverage model, the parallel buffered bulge remover (the sequential `BulgeRemover` is used), gap closing, mismatch correction, paired-end repeat resolution, `SelfConjugateDisruptor`, the relative-coverage component remover and topology removers (off by default).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Spades.cs#L51](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Spades.cs#L51)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.4)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input reads (non-ACGT read as A). |
| `kSizes` | array<integer> | Yes | Strictly increasing odd k sizes, each >= 3. |
| `coverageBound` | number | No | Detected erroneous-connection coverage bound (`cb auto`/`icb auto`); 0 = model did not converge (default). |
| `meanCoverage` | number | No | Detected mean coverage; init cleaning runs only when >= 10 (default 0). |
| `careful` | boolean | No | SPAdes `--careful` configuration: bulge `max_relative_coverage` 0.5 (default false). |
| `minContigLength` | integer | No | Contigs shorter than this are dropped (default 0). |

## Output Schema

Same as `assemble_de_bruijn`: `contigs`, `totalReads`, `assembledReads`, `n50`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: kSizes is null |
| — | ArgumentOutOfRangeException: no k size, an even or < 3 k, sizes not strictly increasing, negative bound/length |

## Examples

300-base random genome, 50-base reads every 5 bases, `kSizes = [15, 23]`: one contig equal to the genome (test `AssembleDeBruijnSpades_ErrorFreeReads_ReconstructGenome`).
