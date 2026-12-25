# binomial_mixture_estimate

Binomial mixture estimates of pan- and core-genome size (micropan binomixEstimate()).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `binomial_mixture_estimate` |
| **Method ID** | `PanGenomeAnalyzer.EstimateBinomialMixture` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Binomial mixture estimates of pan- and core-genome size (micropan binomixEstimate(); Hogg 2007, Snipen 2009): one model per component count K with core size, pan size, BIC and components (detection probability, mixing proportion); best = smallest BIC (widen componentCounts if that is the largest K).

The genomes are first clustered into ortholog groups (`cluster_genes`) and turned into a
presence/absence matrix. Definitions and reference checks:
[Pan_Genome_Growth_Model.md §9](../../../algorithms/PanGenome/Pan_Genome_Growth_Model.md).

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.SizeEstimators.cs#L331](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.SizeEstimators.cs#L331)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomes` | GenomeInput[] | Yes | Genomes with ordered gene lists. |
| `identityThreshold` | number | No | Ortholog-clustering identity (default 0.9). |
| `componentCounts` | array | No | Component counts K to fit (default 3, 4, 5). |
| `coreDetectionProbability` | number | No | Detection probability of core genes, in (0, 1]. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `models` | object[] | Per K: `componentCount`, `coreSize`, `panSize`, `bic`, `components` (`detectionProbability`, `mixingProportion`). |
| `best` | object | The model with the smallest BIC. |

## Errors

No gene cluster, K < 2, or core detection probability outside (0, 1].

## See Also

- [fit_heaps_law](fit_heaps_law.md)
- [gene_presence_absence_matrix](gene_presence_absence_matrix.md)
