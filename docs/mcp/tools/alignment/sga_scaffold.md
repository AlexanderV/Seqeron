# sga_scaffold

sga scaffold of SGA 0.10.15: builds the scaffold graph from paired-end / mate-pair distance estimates (ABySS DistanceEst .de text, e.g. from abyss_distance_est or sga-bam2de), removes repeats by the A-statistic file of sga-astat, polymorphic contigs, inconsistent links and cycles, and writes the .scaf text (first contig, then id,distance,sd,direction,orientation,type links), equal to the program's including line order and strand. minCopyNumber defaults to the 0.3 of the code (the help text says 0.5). With strict or maxSvSize, when several graph walks qualify the program's choice depends on heap addresses; here the walks are taken in creation order.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_scaffold` |
| **Method ID** | `SequenceAssembler.SgaScaffold` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga scaffold of SGA 0.10.15: builds the scaffold graph from paired-end / mate-pair distance estimates (ABySS DistanceEst .de text, e.g. from abyss_distance_est or sga-bam2de), removes repeats by the A-statistic file of sga-astat, polymorphic contigs, inconsistent links and cycles, and writes the .scaf text (first contig, then id,distance,sd,direction,orientation,type links), equal to the program's including line order and strand. minCopyNumber defaults to the 0.3 of the code (the help text says 0.5). With strict or maxSvSize, when several graph walks qualify the program's choice depends on heap addresses; here the walks are taken in creation order.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaScaffold.cs#L172](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaScaffold.cs#L172)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | array | Yes | Contig sequences. |
| `contigIds` | array | Yes | Contig ids, as named in the estimate files. |
| `pairedEndEstimates` | array | No | Texts of the --pe distance estimate files. |
| `matePairEstimates` | array | No | Texts of the --mate-pair distance estimate files. |
| `aStatistic` | string | No | Text of the -a A-statistic file (6 tab-separated columns). |
| `minContigLength` | integer | No | -m minimum contig length (default 0). |
| `uniqueAStatistic` | number | No | -u A-statistic above which a contig is unique (default 20). |
| `minCopyNumber` | number | No | -c minimum estimated copy number (default 0.3). |
| `maxSvSize` | integer | No | -s collapse structural variation smaller than this (default 0 = off). |
| `removeConflicting` | boolean | No | --remove-conflicting (default false). |
| `strict` | boolean | No | --strict (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `scaffolds` | string | The .scaf text. |
| `scaffoldCount` | integer | Scaffolds written. |
| `contigCount` | integer | Contigs in the scaffolds. |
| `singletonCount` | integer | One-contig scaffolds. |
| `cycleContigs` | array | Contigs cut by the strict cycle check. |
