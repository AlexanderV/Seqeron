# assemble_de_bruijn_multik

Iterative multi-k de Bruijn assembly after IDBA-UD (Peng, Leung, Yiu & Chin 2012, Bioinformatics 28:1420).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `assemble_de_bruijn_multik` |
| **Method ID** | `SequenceAssembler.AssembleDeBruijnMultiK` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The first k is the ordinary `assemble_de_bruijn` assembly (its cleaning options apply to that iteration only). For each further k (previous k', d = k - k') the k-mer set is the k-mers of the previous contigs plus the read k-mers whose d + 1 contained k'-mers are all k'-mers of the first/last `min(k, |contig|)` bases of a previous contig (IDBA `IterateHashGraph` / `InsertIterativeKmers`), kept when seen at least `minSupport` times; contigs are the maximal non-branching paths of that set. The contigs of the last k are returned. Not modelled: read correction, local assembly, read-adjacency edges, cleaning of later iterations, scaffolding.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.MultiK.cs#L43](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.MultiK.cs#L43)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md) (section 5.3.1)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array<string> | Yes | Input reads (non-ACGT read as A). |
| `kSizes` | array<integer> | Yes | Strictly increasing k sizes, each >= 2. |
| `minContigLength` | integer | No | Result contig length filter (default 200 = IDBA-UD `--min_contig`, `idba_ud.cpp:79`; the former 100 stays available explicitly). |
| `minSupport` | integer | No | IDBA `--min_support` (default 1). |
| `includeReverseComplement` | boolean | No | Double-stranded model (default true). |
| `clipTips` | boolean | No | Tip clipping of the first iteration (default true). |
| `removeBubbles` | boolean | No | Bubble removal of the first iteration (default true). |
| `coverageCutoff` | number | No | Coverage cut-off of the first iteration (0 = off). |

## Output Schema

Same as `assemble_de_bruijn`: `contigs`, `totalReads`, `assembledReads`, `n50`, `longestContig`, `totalLength`.

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: kSizes is null |
| — | ArgumentOutOfRangeException: no k size, a size < 2, sizes not strictly increasing, minSupport < 1, minContigLength < 0 |

## Examples

`kSizes = [11, 19]`, 36 error-free reads of 40 bases from a 150-base random genome: contigs equal the core `AssembleDeBruijnMultiK` result (test `AssembleDeBruijnMultiK_Binding_DelegatesToCore`).
