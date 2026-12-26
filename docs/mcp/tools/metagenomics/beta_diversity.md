# beta_diversity

Compute beta-diversity (between-sample) distances for two samples.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `beta_diversity` |
| **Method ID** | `MetagenomicsAnalyzer.CalculateBetaDiversity` |
| **Version** | 1.1.0 |
| **Stability** | Stable |

## Description

Given two per-species abundance vectors, computes:

- **Bray-Curtis** dissimilarity `1 - 2·Σ min(aᵢ, bᵢ) / Σ (aᵢ + bᵢ)` (Bray & Curtis 1957)
- **Jaccard distance** `1 - |shared| / |union|` on presence/absence (Jaccard 1901)
- **Shared / unique species** counts (a species is "present" when its abundance is `> 0`)

With `treeNewick` (a rooted tree with a branch length on every non-root node) it also computes unweighted, raw weighted and normalized weighted **UniFrac** (Lozupone & Knight 2005; Lozupone et al. 2007; scikit-bio definitions). Without a tree the three UniFrac fields are `null`.

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs#L648](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs#L648)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sample1Name` | string | Yes | Identifier of sample 1. |
| `sample1` | AbundanceItem[] | Yes | Sample 1 abundance vector. |
| `sample2Name` | string | Yes | Identifier of sample 2. |
| `sample2` | AbundanceItem[] | Yes | Sample 2 abundance vector. |
| `treeNewick` | string | No | Rooted Newick tree; tip names include every species of both samples. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sample1` / `sample2` | string | Echoed sample names. |
| `brayCurtis` | number or null | Bray-Curtis dissimilarity; null when both samples are empty. |
| `jaccardDistance` | number | Jaccard distance on presence/absence. |
| `uniFracDistance` | number or null | Unweighted UniFrac. |
| `weightedUniFracDistance` | number or null | Raw weighted UniFrac. |
| `normalizedWeightedUniFracDistance` | number or null | Normalized weighted UniFrac. |
| `sharedSpecies` | integer | Species present in both. |
| `uniqueToSample1` | integer | Species present only in sample 1. |
| `uniqueToSample2` | integer | Species present only in sample 2. |

## Errors

Negative or non-finite abundances, duplicate species names in a vector, and unusable trees (unrooted, duplicate tips, missing species, a non-root node without a branch length) are rejected. Two empty vectors give `brayCurtis` null and `jaccardDistance` 0.

## Example

**User Prompt:**
> Compare the fish communities of my two tanks.

Tank 1 = Goldfish 6, Guppy 7, Rainbow 4; Tank 2 = Goldfish 10, Guppy 0, Rainbow 6:

**Response:**
```json
{
  "sample1": "Tank 1",
  "sample2": "Tank 2",
  "brayCurtis": 0.3939393939393939,
  "jaccardDistance": 0.3333333333333333,
  "uniFracDistance": null,
  "sharedSpecies": 2,
  "uniqueToSample1": 1,
  "uniqueToSample2": 0,
  "weightedUniFracDistance": null,
  "normalizedWeightedUniFracDistance": null
}
```

Bray-Curtis = 1 − 2·10/33 = 13/33; Jaccard = 1 − 2/3 = 1/3 (Guppy absent in Tank 2).

## References

- [MetagenomicsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs) — `CalculateBetaDiversity`
- Bray J.R. & Curtis J.T. (1957) Ecol. Monogr. 27:325; Jaccard P. (1901); Whittaker R.H. (1960).

## See Also

- [alpha_diversity](alpha_diversity.md) — within-sample diversity
- [differential_abundance](differential_abundance.md) — per-taxon condition comparison
