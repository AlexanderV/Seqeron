# resolve_repeats_with_long_reads

Velvet Rock Band long-read repeat resolution on the de Bruijn graph (Zerbino and Birney 2008; Velvet 1.2.10 `readCoherentGraph.c`, `passageMarker.c`, `run2.c`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `resolve_repeats_with_long_reads` |
| **Method ID** | `SequenceAssembler.ResolveRepeatsWithLongReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Nodes are the unitigs of the double-stranded k-mer graph of `shortReads` + `longReads`; unique nodes follow `isUniqueSolexa` (length > 50 k-mers, coverage against `expectedCoverage` = Velvet `-exp_cov`). Every long read is tracked along the nodes as a chain of passage markers (node, k-mer range, start/finish offsets, reverse-complement twin). `trimLongReadTips` removes the non-unique head and tail of every read path. From every unique node and its twin (`uniqueNodesConnect`) the reads leaving it (finish offset <= 2k) are followed to the first unique node they reach (start offset <= 2k); that node is the destination when at least `longMultCutoff` reads (`-long_mult_cutoff`, default 2) support it, it is the only such node, it is neither the node nor its twin, and the reverse direction from it is reciprocal; otherwise the node (or the destination) is demoted to non-unique. `bypass` absorbs the path of the first supporting read (repeat nodes contribute the read's own bases, the unique destination its sequence and coverage), `updateMembers` merges / advances / offsets the markers of the other reads, `admitGroupies` moves the destination's markers to the new node and the destination is destroyed; repeated to convergence, then 1-1 chains are concatenated. `longCoverageCutoff` (`-long_cov_cutoff`) is `removeLowLongCoverageNodesAndDenounceDubiousReads` (nodes whose integer long coverage / length is below it are removed, the graph is re-concatenated, twice; the markers of the removed nodes are spliced out); `cleanGraph` / `coverageCutoff` run the pre-Rock-Band cleaning of `run2.c` (tip clipping, Tour Bus = `correctGraph`, `clipTipsHard`, `-cov_cutoff`; the DBG unit's functions). The node graph (`velvetNodeGraph`, true by default; R10-WP16, F954-F956) runs the whole stage on Velvet's node graph: long reads are passage markers that add no coverage (`threadSequenceThroughGraph`), the pre-cleaning and `-long_cov_cutoff` act on that graph with the marker splicing of `removeNodeAndDenounceDubiousReads`, `readCoherentGraph.c` is ported function by function (`VelvetReadCoherent`) and Pebble's single-read round follows; 60 real `velvetg` 1.2.10 assemblies (30 `-long`, 30 `-long` + `-shortPaired` + `-coverage_mask`) are identical. This is the default since R21a (A23-11 b): the node-graph route equals the real `velvetg` 1.2.10 on 286/290 `-short` + `-long` assemblies (the 4 other rows are equal with the packaged-binary quirk, F2010), the earlier private-marker unitig-string model (which counted long reads into the coverage and equalled `velvetg` on 2/30 rows, F954) was retired and `velvetNodeGraph = false` is an error. Not modelled: the consensus of the aligned long reads (a `TODO` in `readCoherentGraph.c`); reference reads (`-reference`), `-longPaired`, `-max_coverage` and `-conserveLong` are on `resolve_repeats_with_read_pairs`.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.RockBand.cs#L33](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.RockBand.cs#L33)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.3)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `longReads` | array<string> | Yes | Long reads tracked along the graph (`velveth -long`). |
| `k` | integer | Yes | k-mer size (>= 2, odd recommended). |
| `expectedCoverage` | number | No | Expected k-mer coverage of unique regions > 0 (`-exp_cov`); omitted = `-exp_cov auto` (`estimated_cov`). |
| `shortReads` | array<string> | No | Short reads contributing to the graph and its coverage (`velveth -short`). |
| `longMultCutoff` | integer | No | `-long_mult_cutoff` (default 2). |
| `minContigLength` | integer | No | Contigs shorter than this are dropped (default 0). |
| `longCoverageCutoff` | number | No | `-long_cov_cutoff`: nodes with long-read coverage / length (integer division) below it are removed first; negative = off (default). |
| `coverageCutoff` | number | No | `-cov_cutoff` (0 = off). |
| `cleanGraph` | boolean | No | Run tip clipping, Tour Bus and `clipTipsHard` before Rock Band (default false). |
| `velvetNodeGraph` | boolean | No | Run on Velvet's node graph with long-read passage markers (`readCoherentGraph.c` on the explicit graph, then the single Pebble round of `run2.c`, as `velvetg` does). Default true since R21a; false is an error (the earlier private-marker unitig-string model was retired). Use `cleanGraph` for the whole of `velvetg`. |
| `autoCoverageCutoff` | boolean | No | `-cov_cutoff auto` when `coverageCutoff` is 0 (node graph only; `velvetg` also sets it for `-exp_cov auto` without `-cov_cutoff`). |
| `coverageMask` | integer | No | `-coverage_mask` (node graph only; default 0 = off): regions covered by fewer read positions are lower case; long-read markers count. |
| `velvethHashLength` | boolean | No | The hash length `velveth` uses (`run.c`): k above 31 -> 31, even k -> k-1 (default true since R21a, as `velveth` always does; false = k as given, an even k is then an error). |

## Output Schema

`contigs` (strand-canonical, longest first), `contigCount`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException: longReads is null |
| - | ArgumentOutOfRangeException: k < 2, expectedCoverage <= 0, negative longMultCutoff / minContigLength / coverageCutoff, NaN longCoverageCutoff |

## Examples

A genome `A-R-B-spacer-C-R-D` with a repeat R of 40-90 bp, error-free 50 bp short reads and 180-260 bp long reads spanning R, k = 15-21: the unitigs (A, B+spacer+C, D, R) become one contig through both copies of R plus the repeat unitig itself (test `ResolveRepeats_CorrectLongReadsSpanningRepeats_JoinGenomeThroughRepeat`; oracle `tools/review/oracles/B10/rockband_oracle.py`, 150 cases; `longcov` mode 130 cases for `longCoverageCutoff`).
