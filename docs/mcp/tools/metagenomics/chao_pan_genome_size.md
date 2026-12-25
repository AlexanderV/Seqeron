# chao_pan_genome_size

Chao lower-bound estimate of the pan-genome size (micropan chao()).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `chao_pan_genome_size` |
| **Method ID** | `PanGenomeAnalyzer.EstimatePanGenomeSizeChao` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Chao lower-bound estimate of the pan-genome size, round(S + y1²/(2·y2)) (micropan chao(); S = observed gene clusters, yk = clusters in exactly k genomes). Fails when no cluster is in exactly 2 genomes.

The genomes are first clustered into ortholog groups (`cluster_genes`) and turned into a
presence/absence matrix. Definitions and reference checks:
[Pan_Genome_Growth_Model.md §9](../../../algorithms/PanGenome/Pan_Genome_Growth_Model.md).

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.SizeEstimators.cs#L254](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.SizeEstimators.cs#L254)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomes` | GenomeInput[] | Yes | Genomes with ordered gene lists. |
| `identityThreshold` | number | No | Ortholog-clustering identity (default 0.9). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `panGenomeSize` | integer | round(S + y1²/(2·y2)). |

## Errors

Fails when no gene cluster is present in exactly 2 genomes (micropan stops).

## See Also

- [fit_heaps_law](fit_heaps_law.md)
- [gene_presence_absence_matrix](gene_presence_absence_matrix.md)
