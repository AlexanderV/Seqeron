# abyss_filter_graph

ABySS 2.3.7 abyss-filtergraph (the x-1-rr -> x-2 step of abyss-pe): removes contigs from a contig adjacency graph (ADJ). Order: the contigs listed in removeList; shims (shim = true, default): contigs with in and out edges (smaller degree at most shimMaxDegree, default 1) that add no sequence because the longest in overlap + length + longest out overlap is at most -minOverlap (default 10), each replaced by the edges (u, w) of distance d(u,v) + length + d(v,w) (iterated, lowest degree product / length first); islands shorter than islandLength; tips shorter than tipLength (repeated); contigs shorter than minLength or longer than maxLength; contigs with mean k-mer coverage below minCoverage or at least maxCoverage (the binary also clears already removed or ignored vertices for -C); contigs named in a path of ignorePaths are never removed (except by -C). With fasta, edges whose overlapping sequences disagree are removed. graph = the filtered ADJ graph (written before assembling); with assemble the unambiguous paths (strandSpecific = --SS) are returned in stdout. Compared with the real abyss-filtergraph 2.3.7 on 700 generated graphs (546 change the graph; 311 with FASTA; 281 with --shim-max-degree; 166 with -i; 132 with -r; 274 with paths) and on 80 abyss-pe libraries: graph and standard output byte for byte (R23a, F2146). The 4 of 36 libraries of the R19e corpus whose final unitigs differ from the ABYSS output are explained by this tool.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_filter_graph` |
| **Method ID** | `SequenceAssembler.AbyssFilterGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `abyss-filtergraph` (`FilterGraph/FilterGraph.cc`, `Graph/ContigGraphAlgorithms.h`, `Common/ContigPath.h`, ABySS 2.3.7). In order: `removeList` (`-r`), shim removal (`--shim`, default on: a contig with in and out edges, smaller degree at most `shimMaxDegree`, no self adjacency and `max in-distance + length + max out-distance <= -minOverlap` adds no sequence; it is replaced by the edges `d(u,v) + length + d(v,w)`, in passes sorted by degree product, length and index, contigs next to a branching shim deferred to the next pass), islands shorter than `islandLength`, tips shorter than `tipLength` (repeated), contigs shorter than `minLength` / longer than `maxLength`, mean k-mer coverage below `minCoverage` or (reproducing the binary: also clearing already removed or ignored vertices) at least `maxCoverage`; contigs in a path of `ignorePaths` (`-i`) are never removed except by `maxCoverage`; with `fasta` edges whose overlapping sequences disagree are removed. `graph` is the filtered ADJ graph (written before assembling); `assemble` returns the unambiguous paths (`strandSpecific`: forward vertices only) named one past the largest numeric contig name. In the `abyss-pe` pipeline MergeContigs then turns `x-1-rr.fa` + `x-2.adj1` into the unitigs: the 4 of 36 libraries whose unitigs differ from the ABYSS output (R19e) differ because of shims removed here.

Verified against apt abyss 2.3.7 on 700 generated graphs (sequence-consistent and random complement-closed; 546 change the graph, 311 with FASTA, 281 with `--shim-max-degree`, 166 with `-i`, 132 with `-r`, 274 with paths) and the filtergraph step of 80 `abyss-pe` libraries (44 change the graph): graph and standard output byte for byte (R23a, F2146).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssFilterGraph.cs#L40](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssFilterGraph.cs#L40)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.15)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `adj` | string | Yes | Contig adjacency graph in ADJ format. |
| `k` | integer | Yes | -k k-mer size. |
| `minCoverage` | number | No | -c remove contigs with a mean k-mer coverage below this (default 0). |
| `maxCoverage` | number | No | -C remove contigs with a mean k-mer coverage of at least this (default 0). |
| `minLength` | integer | No | -l remove contigs shorter than this (default 0). |
| `maxLength` | integer | No | -L remove contigs longer than this (default 0). |
| `minOverlap` | integer | No | -m minimum overlap allowed after a shim is removed (default 10). |
| `islandLength` | integer | No | -T remove islands shorter than this (default 0). |
| `tipLength` | integer | No | -t remove tips shorter than this (default 0). |
| `shim` | boolean | No | --shim / --no-shim (default true). |
| `shimMaxDegree` | integer | No | --shim-max-degree (default 1). |
| `assemble` | boolean | No | --assemble: assemble the unambiguous paths. (default: false) |
| `strandSpecific` | boolean | No | --SS: assemble only forward vertices. (default: false) |
| `ignorePaths` | string | No | -i: path file text; the contigs of its paths are not removed. |
| `removeList` | string | No | -r: names (whitespace separated) of contigs to remove first. |
| `fasta` | string | No | Contigs in FASTA format: remove the edges whose overlap disagrees with the sequences. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `graph` | string | The filtered ADJ graph. |
| `stdout` | string | Assembled paths (empty without `assemble`). |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option, unknown contig name or an input the real binary aborts on |

## Change History

- **R23a (F2146)**: new tool.
