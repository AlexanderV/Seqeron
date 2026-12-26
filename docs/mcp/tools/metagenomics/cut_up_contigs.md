# cut_up_contigs

Cut contigs into parts before CONCOCT binning (`cut_up_fasta.py`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `cut_up_contigs` |
| **Method ID** | `MetagenomicsAnalyzer.CutUpContigs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of CONCOCT 1.1.0 `scripts/cut_up_fasta.py`. Without `mergeLast` a contig longer than `chunkSize` is cut every `chunkSize - overlapSize` bases (the last parts are shorter); with it a contig of at least `2 * chunkSize` bases is cut and the remainder is appended to the last part. Other contigs stay whole as part 0. Defaults are the script's (1999 / 1900); the CONCOCT manual uses 10000 / 0 / `mergeLast`. `bed` is the script's `--bedfile`: its start column is `chunkSize * part`, the position of the part only when `overlapSize` is 0 (`start` gives the true position).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.CutUp.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.CutUp.cs)
- Algorithm: [Genome_Binning](../../../algorithms/Metagenomics/Genome_Binning.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | `{ contigId, sequence }`[] | Yes | Contigs. |
| `chunkSize` | integer | No | Part length, `-c` (default 1999). |
| `overlapSize` | integer | No | Overlap, `-o` (default 1900), less than `chunkSize`. |
| `mergeLast` | boolean | No | `-m`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | object[] | `contigId` (`<contig>.concoct_part_<n>`), `originalContigId`, `part`, `sequence`, `start`, `bedStart`, `bedEnd`. |
| `bed` | string | BED file of the script. |

## Errors

`chunkSize` < 1, `overlapSize` >= `chunkSize`, or a null id / sequence.

## Example

The complete input and output are in [cut_up_contigs.mcp.json](cut_up_contigs.mcp.json).

## See Also

- [bin_contigs](bin_contigs.md)
