# resolve_repeats_with_read_pairs

Velvet Pebble read-pair repeat resolution on the de Bruijn graph (Zerbino, Birney et al. 2009; Velvet 1.2.10 `shortReadPairs.c`, `scaffold.c`, `readCoherentGraph.c`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `resolve_repeats_with_read_pairs` |
| **Method ID** | `SequenceAssembler.ResolveRepeatsWithReadPairs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Nodes are the unitigs of the double-stranded k-mer graph of all reads; unique nodes follow `isUniqueSolexa` (length > 50 k-mers, coverage against `expectedCoverage` = Velvet `-exp_cov`). Both mates of every pair are placed on the nodes; read-pair connections (distance and variance from the insert size) are kept when they have at least `minPairCount` pairs (`-min_pair_count`) and at least `pairedExpFraction` (`-paired_exp_fraction`) of the expected count. From every unique node (and its twin) the nodes within insert distance are explored, the unique consistent path through repeat nodes is absorbed and the next unique node is merged, joining unique nodes through the repeat; repeated to convergence. Pairs are FR (read 1 forward, read 2 on the opposite strand); `insertLength` is the fragment length (`-ins_length`). Not modelled: `correctGraphLocally`, single-read connections, gap jumps, mate-pair libraries (long reads / Rock Band: see `resolve_repeats_with_long_reads`).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.Pebble.cs#L31](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.Pebble.cs#L31)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.2)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `pairs` | array<object> | Yes | Read pairs `{read1, read2}` as sequenced (FR). |
| `k` | integer | Yes | k-mer size (>= 2, odd recommended). |
| `insertLength` | number | Yes | Fragment length > 0 (`-ins_length`). |
| `insertStdDev` | number | Yes | Insert length standard deviation > 0. |
| `expectedCoverage` | number | Yes | Expected k-mer coverage of unique regions > 0 (`-exp_cov`). |
| `minPairCount` | integer | No | `-min_pair_count` (default 5). |
| `pairedExpFraction` | number | No | `-paired_exp_fraction` (default 0.1). |
| `minContigLength` | integer | No | Contigs shorter than this are dropped (default 0). |
| `extraReads` | array<string> | No | Additional unpaired reads contributing to the graph. |

## Output Schema

`contigs` (strand-canonical, longest first), `contigCount`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException: pairs is null |
| - | ArgumentOutOfRangeException: k < 2, insertLength / insertStdDev / expectedCoverage <= 0, negative minPairCount / pairedExpFraction / minContigLength |

## Examples

A genome `A-R-B-spacer-C-R-D` with a 40 bp repeat R, 30 bp FR pairs from 200 +- 15 bp fragments, k = 15: the unitigs (A, B+spacer+C, D, R) become one contig through the repeat plus the repeat (test `Binding_DelegatesToCore_AndJoinsThroughRepeat`; oracle `tools/review/oracles/B10/pebble_oracle.py`).
