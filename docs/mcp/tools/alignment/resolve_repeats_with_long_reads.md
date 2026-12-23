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

Nodes are the unitigs of the double-stranded k-mer graph of `shortReads` + `longReads`; unique nodes follow `isUniqueSolexa` (length > 50 k-mers, coverage against `expectedCoverage` = Velvet `-exp_cov`). Every long read is tracked along the nodes as a chain of passage markers (node, k-mer range, start/finish offsets, reverse-complement twin). `trimLongReadTips` removes the non-unique head and tail of every read path. From every unique node and its twin (`uniqueNodesConnect`) the reads leaving it (finish offset <= 2k) are followed to the first unique node they reach (start offset <= 2k); that node is the destination when at least `longMultCutoff` reads (`-long_mult_cutoff`, default 2) support it, it is the only such node, it is neither the node nor its twin, and the reverse direction from it is reciprocal; otherwise the node (or the destination) is demoted to non-unique. `bypass` absorbs the path of the first supporting read (repeat nodes contribute the read's own bases, the unique destination its sequence and coverage), `updateMembers` merges / advances / offsets the markers of the other reads, `admitGroupies` moves the destination's markers to the new node and the destination is destroyed; repeated to convergence, then 1-1 chains are concatenated. `longCoverageCutoff` (`-long_cov_cutoff`) is `removeLowLongCoverageNodesAndDenounceDubiousReads` (nodes whose integer long coverage / length is below it are removed, the graph is re-concatenated, twice; the markers of the removed nodes are spliced out); `cleanGraph` / `coverageCutoff` run the pre-Rock-Band cleaning of `run2.c` (tip clipping, Tour Bus = `correctGraph`, `clipTipsHard`, `-cov_cutoff`; the DBG unit's functions). The node graph (R10-WP16, F954-F956) runs the whole stage on Velvet's node graph: long reads are passage markers that add no coverage (`threadSequenceThroughGraph`), the pre-cleaning and `-long_cov_cutoff` act on that graph with the marker splicing of `removeNodeAndDenounceDubiousReads`, `readCoherentGraph.c` is ported function by function (`VelvetReadCoherent`) and Pebble's single-read round follows; 60 real `velvetg` 1.2.10 assemblies (30 `-long`, 30 `-long` + `-shortPaired` + `-coverage_mask`) are identical. Defaults are those of `velvetg` 1.2.10 (R24a): every parameter left out behaves as the option left off the command line (`expectedCoverage` omitted = `-exp_cov auto`, which implies `-cov_cutoff auto`; contigs keep lower-case letters where uncovered). At these settings the contigs equal the real `velvetg` on the default-option corpus (`velvet_default_real_oracle.py`). Not modelled: the consensus of the aligned long reads (a `TODO` in `readCoherentGraph.c`); reference reads (`-reference`), `-longPaired`, `-max_coverage` and `-conserveLong` are on `resolve_repeats_with_read_pairs`.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.RockBand.cs#L37](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.RockBand.cs#L37)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.3)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `longReads` | array<string> | Yes | Long reads that are tracked along the graph (Velvet velveth -long). |
| `k` | integer | Yes | k-mer size (>= 2, odd recommended). |
| `expectedCoverage` | number | No | Expected k-mer coverage of unique regions > 0 (Velvet -exp_cov); omitted = -exp_cov auto (estimated_cov). |
| `shortReads` | array<string> | No | Optional short reads that contribute to the graph and its coverage (velveth -short). |
| `longMultCutoff` | integer | No | Velvet -long_mult_cutoff (default 2): minimum number of long reads required to merge two nodes. |
| `minContigLength` | integer | No | Contigs shorter than this are dropped (default 0). |
| `longCoverageCutoff` | number | No | Velvet -long_cov_cutoff: nodes with long-read coverage / length below it are removed before Rock Band (negative = off, default). (default: -1) |
| `coverageCutoff` | number | No | Velvet -cov_cutoff: omitted = option not given (-exp_cov auto then implies auto); 0 = no removal. |
| `cleanGraph` | boolean | No | Velvet's graph cleaning (tip clipping, Tour Bus, clipTipsHard). Default true as velvetg; false = the raw graph. (default: true) |
| `autoCoverageCutoff` | boolean | No | Velvet -cov_cutoff auto (cut-off = estimated coverage / 2) when coverageCutoff is omitted. Omitted = on exactly when expectedCoverage is omitted (-exp_cov auto); false = never. |
| `coverageMask` | integer | No | Velvet -coverage_mask (default 1 as velvetg; 0 = off): regions of a contig covered by fewer read positions are returned in lower case; long-read markers count. |
| `velvethHashLength` | boolean | No | Use the hash length velveth really uses (run.c: k above 31 -> 31, even k -> k-1); default true since R21a (velveth always does this); false = k as given (an even k then throws). (default: true) |
| `emulatePackagedVelvetgUnguardedRead` | boolean | No | Reproduce the packaged velvetg 1.2.10 binary's cleanUpRedundancy read (F1190). Default true (the real binary); false = the published guarded text. (default: true) |
| `minPairCount` | integer | No | Velvet -min_pair_count (default 5): threshold for the single-read connections of the Pebble round that follows Rock Band. |

## Output Schema

`contigs` (strand-canonical, longest first), `contigCount`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException: longReads is null |
| - | ArgumentOutOfRangeException: k < 2, expectedCoverage <= 0, negative longMultCutoff / minContigLength / coverageCutoff, NaN longCoverageCutoff |

## Examples

A genome `A-R-B-spacer-C-R-D` with a repeat R of 40-90 bp, error-free 50 bp short reads and 180-260 bp long reads spanning R, k = 15-21: the unitigs (A, B+spacer+C, D, R) become one contig through both copies of R plus the repeat unitig itself (test `ResolveRepeats_CorrectLongReadsSpanningRepeats_JoinGenomeThroughRepeat`; oracle `tools/review/oracles/B10/rockband_oracle.py`, 150 cases; `longcov` mode 130 cases for `longCoverageCutoff`).
