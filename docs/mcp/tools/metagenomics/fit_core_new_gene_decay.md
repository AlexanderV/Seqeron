# fit_core_new_gene_decay

Extrapolate core genome and new genes per genome (Tettelin 2005 exponential decay).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `fit_core_new_gene_decay` |
| **Method ID** | `PanGenomeAnalyzer.FitExponentialDecay` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Extrapolate the core genome and the new genes per added genome (Tettelin et al. 2005): F(n) = Amplitude·exp(−n/DecayConstant) + Asymptote fitted by least squares to the mean counts over all genome combinations (core: n = 1..G, needs >= 3 genomes; new genes: n = 2..G, needs >= 4). Asymptote is the core-genome size, or the new genes per genome tg(θ). Converged is false (parameters null) when the data have no finite exponential fit.

The genomes are first clustered into ortholog groups (`cluster_genes`) and turned into a
presence/absence matrix. Definitions and reference checks:
[Pan_Genome_Growth_Model.md §9](../../../algorithms/PanGenome/Pan_Genome_Growth_Model.md).

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.SizeEstimators.cs#L77](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.SizeEstimators.cs#L77)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomes` | GenomeInput[] | Yes | Genomes with ordered gene lists. |
| `identityThreshold` | number | No | Ortholog-clustering identity (default 0.9). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `coreGenes` | object | Core fit over n = 1..G: `amplitude`, `decayConstant`, `asymptote` (Ω), their standard errors, `rSquared`, `converged`, `firstGenomeCount`, `meanCurve`. |
| `newGenes` | object | Same for new genes over n = 2..G; `asymptote` is tg(θ). |

## Errors

None. Without a finite least-squares exponential (core G < 3, new genes G < 4, or no interior minimum) `converged` is false and the parameters are null.

## See Also

- [fit_heaps_law](fit_heaps_law.md)
- [gene_presence_absence_matrix](gene_presence_absence_matrix.md)
