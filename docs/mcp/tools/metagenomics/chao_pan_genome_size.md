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

`sequenceType`, `emulateCdHitWordFilter` and `compareBothStrands` are the clustering options of [cluster_genes](cluster_genes.md). `presenceAbsence` (one row per genome, `{ genomeId, genePresence: [{ clusterId, present }] }`) replaces `genomes`; give exactly one of the two.

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.SizeEstimators.cs#L578](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.SizeEstimators.cs#L578)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomes` | object[] | No | Genomes (id + ordered list of genes). |
| `identityThreshold` | number | No | Sequence-identity threshold for ortholog clustering (default 0.9). |
| `sequenceType` | string | No | Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit). |
| `emulateCdHitWordFilter` | boolean | No | Reproduce the CD-HIT program's short-word filter and candidate order (default false). |
| `compareBothStrands` | boolean | No | Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true). |
| `presenceAbsence` | object[] | No | Presence/absence rows (one per genome) to use instead of genomes, e.g. from gene_presence_absence_matrix or another pan-genome tool; the clustering options then do not apply. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `panGenomeSize` | integer | round(S + y1²/(2·y2)). |

## Errors

Fails when no gene cluster is present in exactly 2 genomes (micropan stops).

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): With `presenceAbsence` (already clustered) a non-default `identityThreshold`, `sequenceType`, `emulateCdHitWordFilter` or `compareBothStrands`.

## See Also

- [fit_heaps_law](fit_heaps_law.md)
- [gene_presence_absence_matrix](gene_presence_absence_matrix.md)
