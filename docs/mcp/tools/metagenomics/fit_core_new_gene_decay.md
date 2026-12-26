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

`sequenceType`, `emulateCdHitWordFilter` and `compareBothStrands` are the clustering options of [cluster_genes](cluster_genes.md). `presenceAbsence` (one row per genome, `{ genomeId, genePresence: [{ clusterId, present }] }`) replaces `genomes`; give exactly one of the two.

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.SizeEstimators.cs#L80](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.SizeEstimators.cs#L80)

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
| `coreGenes` | object | Core fit over n = 1..G: `amplitude`, `decayConstant`, `asymptote` (Ω), their standard errors, `rSquared`, `converged`, `firstGenomeCount`, `meanCurve`. |
| `newGenes` | object | Same for new genes over n = 2..G; `asymptote` is tg(θ). |

## Errors

None. Without a finite least-squares exponential (core G < 3, new genes G < 4, or no interior minimum) `converged` is false and the parameters are null.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): With `presenceAbsence` (already clustered) a non-default `identityThreshold`, `sequenceType`, `emulateCdHitWordFilter` or `compareBothStrands`.

## See Also

- [fit_heaps_law](fit_heaps_law.md)
- [gene_presence_absence_matrix](gene_presence_absence_matrix.md)
