# abyss_simple_graph

ABySS 2.3.7 SimpleGraph: for every seed contig searches the contig graph for paths that satisfy its distance estimates and returns the unique path, or the common prefix and suffix around an N node. Equal to the real binary on 233 generated runs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_simple_graph` |
| **Method ID** | `SequenceAssembler.AbyssSimpleGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `SimpleGraph` (`SimpleGraph/SimpleGraph.cpp`) on the shared constrained search.

Verification against apt abyss 2.3.7: 233 generated runs equal (paths and statistics); 7 aborted runs fail.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssSimpleGraph.cs#L31](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssSimpleGraph.cs#L31)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.16)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `graph` | string | Yes | Contig graph (any ABySS format). |
| `dist` | string | Yes | Distance estimates (.dist). |
| `k` | integer | Yes | -k k-mer size. |
| `minPairs` | integer | No | -n minimum pairs (default 0). |
| `seedLength` | integer | No | -s minimum seed length (default 0). |
| `distanceError` | integer | No | -d distance error (default 6). |
| `scaffold` | boolean | No | --scaffold (default true). |
| `extend` | boolean | No | --extend (default false). |
| `maxCost` | integer | No | --max-cost: vertices the search of one seed may visit (0 to 4294967295; default 100000). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `paths` | array | Seed name and path |
| `stdout` | string | Statistics |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option or an input the real binary aborts on |

## Change History

- **R25a (F2300-F2306)**: new tool.
