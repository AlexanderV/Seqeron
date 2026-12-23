# abyss_convert_graph

Converts a contig graph between the ABySS formats as abyss-todot does: the input (adj, GraphViz dot, GFA 1 / 2, ASQG or a contig FASTA) is detected from its first character, the output is adj, dot, dot-meancov, gfa1, gfa2, asqg or sam. Equal to the real abyss-todot on 238 generated runs; like the binary it cannot read back a SAM graph.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `abyss_convert_graph` |
| **Method ID** | `SequenceAssembler.ConvertAbyssGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of `read_graph` / `write_graph` (`Graph/GraphIO.h` with AdjIO, DotIO, GfaIO, AsqgIO, SAMIO, FastaIO). The other output formats (`--dot`, `--gfa1`, `--gfa2`, `--asqg`, `--sam`) of the ADJ-producing tools are obtained with this tool from their ADJ output.

Verification against apt abyss 2.3.7: 238 generated abyss-todot runs equal; 22 aborted runs fail (reading SAM).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.AbyssGraphIO.cs#L42](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.AbyssGraphIO.cs#L42)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.16)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `graph` | string | Yes | The input graph. |
| `k` | integer | Yes | -k k-mer size (default edge distance -(k-1)). |
| `format` | string | No | Output format: adj, dot (default), dot-meancov, gfa1, gfa2, asqg or sam. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `result` | string | The converted graph |

## Errors

| Code | Message |
|------|---------|
| - | ArgumentException / InvalidOperationException: null input, invalid option or an input the real binary aborts on |

## Change History

- **R25a (F2300-F2306)**: new tool.
