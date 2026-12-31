# sga_bam2de

sga-bam2de.pl of SGA 0.10.15: distance estimates between contigs for sga_scaffold from read pairs aligned to the contigs (SAM, e.g. bwa_aln with reads2, maxGapOpens 0 and noSmithWaterman, as sga-align does). It runs abyss-fixmate, drops fragment sizes seen fewer than 3 times and runs DistanceEst. Returns the .de and .hist texts. Alignments shorter than minAlign (100) are ignored: lower it for short reads.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_bam2de` |
| **Method ID** | `SequenceAssembler.SgaBamToDe` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga-bam2de.pl of SGA 0.10.15: distance estimates between contigs for sga_scaffold from read pairs aligned to the contigs (SAM, e.g. bwa_aln with reads2, maxGapOpens 0 and noSmithWaterman, as sga-align does). It runs abyss-fixmate, drops fragment sizes seen fewer than 3 times and runs DistanceEst. Returns the .de and .hist texts. Alignments shorter than minAlign (100) are ignored: lower it for short reads.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaBamTools.cs#L211](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaBamTools.cs#L211)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samLines` | array | Yes | SAM lines: @SQ header lines and alignment records. |
| `minPairs` | integer | No | -n: minimum pairs linking two contigs (default 5). |
| `minContigLength` | integer | No | -m: minimum contig length (default 200). |
| `minDistance` | integer | No | --mind: smallest distance tested (default -99). |
| `minAlign` | integer | No | --mina: minimum alignment length (default 100). |
| `kmer` | integer | No | -k passed to DistanceEst (default 99). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `de` | string | prefix.de (input of sga_scaffold). |
| `histogram` | string | prefix.hist: fragment sizes seen at least 3 times. |
