# sga_astat

sga-astat.py of SGA 0.10.15: Myers' A-statistic and copy number of every contig from the reads aligned to it (SAM; the script reads the same from BAM). The arrival rate comes from the longest contigs and is re-estimated from contigs with an A-statistic above 30. Returns the .astat text sga_scaffold reads. Fails where the script divides by zero.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_astat` |
| **Method ID** | `SequenceAssembler.SgaAStat` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga-astat.py of SGA 0.10.15: Myers' A-statistic and copy number of every contig from the reads aligned to it (SAM; the script reads the same from BAM). The arrival rate comes from the longest contigs and is re-estimated from contigs with an A-statistic above 30. Returns the .astat text sga_scaffold reads. Fails where the script divides by zero.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaBamTools.cs#L80](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaBamTools.cs#L80)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samLines` | array | Yes | SAM lines: @SQ header lines and alignment records in file order. |
| `minLength` | integer | No | -m: only contigs at least this long are written and re-estimate the rate (default 0). |
| `bootstrapContigs` | integer | No | -b: longest contigs of the initial estimate (default 20). |
| `iterations` | integer | No | -n: bootstrap iterations (default 3). |
| `genomeSize` | integer | No | -g: genome size; 0 (default) estimates it. |
| `noDuplicates` | boolean | No | --no-duplicates: count consecutive alignments at one position once. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `aStat` | string | The .astat text (input of sga_scaffold). |
| `arrivalRate` | number | Read arrival rate used. |
| `genomeSize` | integer | Genome size used. |
