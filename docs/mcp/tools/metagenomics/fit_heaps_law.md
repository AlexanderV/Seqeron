# fit_heaps_law

Fit Heaps' law to the pan-genome new-gene-discovery curve.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `fit_heaps_law` |
| **Method ID** | `PanGenomeAnalyzer.FitHeapsLaw` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Clusters the genomes into ortholog groups, builds the presence/absence matrix, then fits
Heaps' law `n(N) = Intercept · N^(-Alpha)` to the number of *new* gene clusters contributed by
the N-th genome (micropan `heaps()`, Tettelin et al. 2008). By default the curve is the mean
over **all** genome orderings (closed form; the n.perm → ∞ limit of micropan's sampling), so the
result does not depend on the genome order. `permutations > 0` samples that many orderings with a
fixed seed (`1` = the given genome order; larger values shuffle the genomes sorted by id). The
pan-genome is **open** when `Alpha < 1`. With only two genomes, or no new cluster at any N, the
data do not determine α and `Alpha = 1` (not open) is returned.

`sequenceType`, `emulateCdHitWordFilter` and `compareBothStrands` are the clustering options of [cluster_genes](cluster_genes.md). `presenceAbsence` (one row per genome, `{ genomeId, genePresence: [{ clusterId, present }] }`) replaces `genomes`; give exactly one of the two.

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.cs#L1398](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.cs#L1398)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomes` | object[] | No | Genomes (id + ordered list of genes). |
| `identityThreshold` | number | No | Sequence-identity threshold for ortholog clustering (default 0.9). |
| `permutations` | integer | No | 0 (default): average over all genome orderings (exact, order-independent). > 0: sample that many orderings (micropan n.perm; 1 = the given genome order). |
| `sequenceType` | string | No | Gene alphabet of the clustering: 'auto' (default), 'nucleotide' (cd-hit-est) or 'protein' (cd-hit). |
| `emulateCdHitWordFilter` | boolean | No | Reproduce the CD-HIT program's short-word filter and candidate order (default false). |
| `compareBothStrands` | boolean | No | Nucleotide genes: also compare the reverse complement (cd-hit-est -r 1, default true). |
| `presenceAbsence` | object[] | No | Presence/absence rows (one per genome) to use instead of genomes, e.g. from gene_presence_absence_matrix or another pan-genome tool; the clustering options then do not apply. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `intercept` | number | Heaps' law intercept K ∈ [0, 10000]. |
| `alpha` | number | Decay exponent α ∈ [0, 2]. |
| `isOpen` | boolean | `true` when α < 1 (open pan-genome). |

## Errors

None. Fewer than 2 genomes yields a degenerate closed fit `(0, 0, false)`.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): With `presenceAbsence` (already clustered) a non-default `identityThreshold`, `sequenceType`, `emulateCdHitWordFilter` or `compareBothStrands`.

## Example

**User Prompt:**
> Is this pan-genome open? Each genome adds exactly one new gene.

With `permutations = 1` on a constant new-gene curve:

**Response:**
```json
{ "intercept": 1.0, "alpha": 0.0, "isOpen": true }
```

A flat new-gene curve fits α = 0, K = 1 → open.

## References

- [PanGenomeAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.cs) — `FitHeapsLaw`
- Tettelin H. et al. (2008) Curr. Opin. Microbiol. 11:472; micropan `heaps()`.

## See Also

- [construct_pangenome](construct_pangenome.md)
- [gene_presence_absence_matrix](gene_presence_absence_matrix.md)
