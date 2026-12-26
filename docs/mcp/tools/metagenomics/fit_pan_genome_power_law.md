# fit_pan_genome_power_law

Pan-genome size power law P(N) = κ·N^γ (Tettelin et al. 2008).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `fit_pan_genome_power_law` |
| **Method ID** | `PanGenomeAnalyzer.FitPanGenomePowerLaw` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Fit the pan-genome size power law P(N) = Kappa · N^Gamma (Heaps' law; Tettelin et al. 2008) by least squares to the median pan-genome size of N = 1..G genomes over the genome combinations. Open when Gamma > 0 (any growth of the medians gives Gamma > 0; check fit_heaps_law Alpha too). Converged is false (values null) with fewer than 2 genomes or no genes.

Unweighted least squares on the median number of gene clusters of N genomes over the genome combinations, N = 1..G; open when γ > 0. The new-gene exponent α is [fit_heaps_law](fit_heaps_law.md).

The genomes are first clustered into ortholog groups (`cluster_genes`) and turned into a
presence/absence matrix. Definitions and reference checks:
[PanGenome_Core_Accessory.md](../../../algorithms/Metagenomics/PanGenome_Core_Accessory.md).

`sequenceType`, `emulateCdHitWordFilter` and `compareBothStrands` are the clustering options of [cluster_genes](cluster_genes.md). `presenceAbsence` (one row per genome, `{ genomeId, genePresence: [{ clusterId, present }] }`) replaces `genomes`; give exactly one of the two.

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.SizeEstimators.cs#L353](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.SizeEstimators.cs#L353)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomes` | object[] | No | Genomes (id + ordered list of genes). |
| `identityThreshold` | number | No | Sequence-identity threshold for ortholog clustering (default 0.9). |
| `maxCombinations` | integer | No | Largest number of genome combinations evaluated per N; above it that many random combinations are drawn (fixed seed, default 1000). |
| `sequenceType` | string | No | Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit). |
| `emulateCdHitWordFilter` | boolean | No | Reproduce the CD-HIT program's short-word filter and candidate order (default false). |
| `compareBothStrands` | boolean | No | Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true). |
| `presenceAbsence` | object[] | No | Presence/absence rows (one per genome) to use instead of genomes, e.g. from gene_presence_absence_matrix or another pan-genome tool; the clustering options then do not apply. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `kappa` | number or null | κ. |
| `gamma` | number or null | γ. |
| `kappaStandardError` | number or null | Asymptotic standard error of κ (needs 3 genomes). |
| `gammaStandardError` | number or null | Asymptotic standard error of γ. |
| `rSquared` | number or null | Of the fitted medians; null for a constant curve. |
| `isOpen` | boolean | γ > 0. |
| `converged` | boolean | False with fewer than 2 genomes or no genes. |
| `medianCurve` | number[] | Median pan-genome size for N = 1..G. |

## Errors

`maxCombinations` < 1, invalid input (both or neither of `genomes` / `presenceAbsence`) or `identityThreshold` outside [0, 1] is rejected.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): With `presenceAbsence` (already clustered) a non-default `identityThreshold`, `sequenceType`, `emulateCdHitWordFilter` or `compareBothStrands`.

## Examples

Four genomes whose gene families occur in 4, 2 and 1 genomes give:

```json
{"kappa": 1.8435167952673968, "gamma": 0.36116486438320217, "kappaStandardError": 0.2882897924716021, "gammaStandardError": 0.1460589057913148, "rSquared": 0.7715250682716268, "isOpen": true, "converged": true, "medianCurve": [2, 2, 3, 3]}
```

## See Also

- [fit_heaps_law](fit_heaps_law.md)
- [gene_presence_absence_matrix](gene_presence_absence_matrix.md)
