# merge_cutup_clustering

Merge the clustering of cut up contigs back to the contigs (`merge_cutup_clustering.py`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `merge_cutup_clustering` |
| **Method ID** | `MetagenomicsAnalyzer.MergeCutupClustering` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of CONCOCT 1.1.0 `scripts/merge_cutup_clustering.py`: every original contig takes the most frequent cluster of its parts `<contig>.concoct_part_<n>` (tie: the one seen first); an id without the suffix is its own contig; a repeated part id replaces the earlier line.

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.CutUp.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.CutUp.cs)
- Algorithm: [Genome_Binning](../../../algorithms/Metagenomics/Genome_Binning.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assignments` | `{ contigId, clusterId }`[] | Yes | The lines of `clustering_gt<L>.csv`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | object[] | `contigId`, `clusterId`, one per original contig in order of first appearance. |
| `conflicts[]` | object[] | `contigId`, `votes[]` (`clusterId`, `parts`), `chosenClusterId`: the contigs whose parts disagreed. |

## Errors

A null contig id.

## Example

The complete input and output are in [merge_cutup_clustering.mcp.json](merge_cutup_clustering.mcp.json).

## See Also

- [bin_contigs](bin_contigs.md)
