# sga_scaffold2fasta

sga scaffold2fasta of SGA 0.10.15: FASTA of the scaffolds of a .scaf file. Give contigs and contigIds (-f) or asqg (-a, the contig graph of sga assemble); only with the graph are gaps filled by walks (graphResolve unique, best-unique, best-any or none). useOverlap joins contigs with a negative estimate by their overlap (≥ 20 bases, error rate < 0.05); other gaps become at least minGapLength N.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_scaffold2fasta` |
| **Method ID** | `SequenceAssembler.SgaScaffoldToFasta` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga scaffold2fasta of SGA 0.10.15: FASTA of the scaffolds of a .scaf file. Give contigs and contigIds (-f) or asqg (-a, the contig graph of sga assemble); only with the graph are gaps filled by walks (graphResolve unique, best-unique, best-any or none). useOverlap joins contigs with a negative estimate by their overlap (≥ 20 bases, error rate < 0.05); other gaps become at least minGapLength N.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaScaffold2Fasta.cs#L72](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaScaffold2Fasta.cs#L72)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `scaffolds` | string | Yes | Text of the .scaf file. |
| `contigs` | array | No | Contig sequences (-f). |
| `contigIds` | array | No | Contig ids (-f). |
| `asqg` | string | No | ASQG contig graph text (-a). |
| `graphResolve` | string | No | -g: unique (default), best-unique, best-any or none. |
| `distanceFactor` | number | No | -d accepted distance in standard deviations (default 3). |
| `useOverlap` | boolean | No | --use-overlap (default false). |
| `minGapLength` | integer | No | --min-gap-length (default 25). |
| `noSingletons` | boolean | No | --no-singleton (default false). |
| `writeUnplaced` | boolean | No | --write-unplaced (default false). |
| `writeNames` | boolean | No | --write-names (default false). |
| `minLength` | integer | No | -m shortest unplaced contig written (default 200). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `fasta` | string | The FASTA file the program writes. |
| `scaffoldCount` | integer | Scaffolds written. |
| `gapsAttempted` | integer | Links processed. |
| `gapsResolved` | integer | Links closed by a walk or an overlap. |
