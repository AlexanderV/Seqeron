# genome_fluidity

Genome fluidity and its jackknife variance (Kislyuk et al. 2011).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `genome_fluidity` |
| **Method ID** | `PanGenomeAnalyzer.EstimateGenomeFluidity` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Genome fluidity (Kislyuk et al. 2011): mean over genome pairs of the unique gene families divided by all gene families of the pair, with the jackknife (leave-one-genome-out) variance and standard error (null with fewer than 3 genomes).

`variance` = (N−1)/N·Σ_i(φ⁽ⁱ⁾ − φ)², φ⁽ⁱ⁾ being the fluidity without genome i (Kislyuk et al. 2011, Eqs. 2-3). It is not the standard deviation of randomly drawn pairs that micropan `fluidity()` reports.

The genomes are first clustered into ortholog groups (`cluster_genes`) and turned into a
presence/absence matrix. Definitions and reference checks:
[PanGenome_Core_Accessory.md](../../../algorithms/Metagenomics/PanGenome_Core_Accessory.md).

`sequenceType`, `emulateCdHitWordFilter` and `compareBothStrands` are the clustering options of [cluster_genes](cluster_genes.md). `presenceAbsence` (one row per genome, `{ genomeId, genePresence: [{ clusterId, present }] }`) replaces `genomes`; give exactly one of the two.

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.SizeEstimators.cs#L231](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.SizeEstimators.cs#L231)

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
| `fluidity` | number | Genome fluidity φ. |
| `variance` | number or null | Jackknife variance; null with fewer than 3 genomes. |
| `standardError` | number or null | Square root of the variance. |
| `genomeCount` | integer | N. |

## Errors

Invalid input (both or neither of `genomes` / `presenceAbsence`, `identityThreshold` outside [0, 1]) is rejected.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): With `presenceAbsence` (already clustered) a non-default `identityThreshold`, `sequenceType`, `emulateCdHitWordFilter` or `compareBothStrands`.

## Examples

Four genomes whose gene families occur in 4, 2 and 1 genomes give:

```json
{"fluidity": 0.3333333333333333, "variance": 0.013888888888888888, "standardError": 0.11785113019775792, "genomeCount": 4}
```

## See Also

- [fit_heaps_law](fit_heaps_law.md)
- [gene_presence_absence_matrix](gene_presence_absence_matrix.md)
