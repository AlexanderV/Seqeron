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

`sequenceType`, `emulateCdHitWordFilter` and `compareBothStrands` are the clustering options of [cluster_genes](cluster_genes.md). `presenceAbsence` (one row per genome, `{ genomeId, genePresence: [{ clusterId, present }] }`) replaces `genomes`; give exactly one of the two.

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.SizeEstimators.cs#L655](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.SizeEstimators.cs#L655)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomes` | object[] | No | Genomes (id + ordered list of genes). |
| `identityThreshold` | number | No | Sequence-identity threshold for ortholog clustering (default 0.9). |
| `componentCounts` | integer[] | No | Component counts K to fit, each >= 2 (default 3, 4, 5). |
| `coreDetectionProbability` | number | No | Detection probability of core genes, in (0, 1] (default 1). |
| `sequenceType` | string | No | Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit). |
| `emulateCdHitWordFilter` | boolean | No | Reproduce the CD-HIT program's short-word filter and candidate order (default false). |
| `compareBothStrands` | boolean | No | Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true). |
| `presenceAbsence` | object[] | No | Presence/absence rows (one per genome) to use instead of genomes, e.g. from gene_presence_absence_matrix or another pan-genome tool; the clustering options then do not apply. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `models` | object[] | Per K: `componentCount`, `coreSize`, `panSize`, `bic`, `components` (`detectionProbability`, `mixingProportion`). |
| `best` | object | The model with the smallest BIC. |

## Errors

No gene cluster, K < 2, or core detection probability outside (0, 1].

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): With `presenceAbsence` (already clustered) a non-default `identityThreshold`, `sequenceType`, `emulateCdHitWordFilter` or `compareBothStrands`.

## See Also

- [fit_heaps_law](fit_heaps_law.md)
- [gene_presence_absence_matrix](gene_presence_absence_matrix.md)
