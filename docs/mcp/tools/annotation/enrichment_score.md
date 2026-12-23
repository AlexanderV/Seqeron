# enrichment_score

Compute a GSEA-like running-sum enrichment score.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `enrichment_score` |
| **Method ID** | `TranscriptomeAnalyzer.CalculateEnrichmentScore` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Walks the ranked gene list (Subramanian et al. 2005), adding `|metric|^weight / Σ|metric|^weight` when a gene is in the gene
set and subtracting `1/misses` otherwise, and returns the largest deviation from zero. Without `rankingMetric` every gene of
the set adds `1/hits` (unweighted Kolmogorov-Smirnov score); with it the genes are sorted by decreasing metric and the
standard weighted GSEA score results. A positive score means the set is enriched near the top of the ranking; a negative
score, near the bottom. When the highest and the lowest deviation are equally large the negative one is returned, as in the
Broad Institute's GSEA. The score is 0 when the ranked list contains all or none of the set.

With `permutations > 0` the gene labels are permuted (pre-ranked GSEA): the normalised score divides by the mean null score of
the same sign, and the p-value is `(1 + null scores at least as extreme) / (1 + null scores)` of the same sign.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.cs#L738](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs#L738)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rankedGenes` | string[] | Yes | Gene IDs ordered by ranking metric |
| `geneSet` | string[] | Yes | Gene IDs in the tested set |
| `rankingMetric` | number[] | No | Metric of every ranked gene (e.g. log2 fold change) |
| `weight` | number | No | Exponent of the metric (default 1; 0 = unweighted) |
| `permutations` | integer | No | Gene permutations for NES and p-value (default 0 = score only) |
| `seed` | integer | No | Random seed (default 1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | number | Enrichment score (max running-sum deviation) |
| `normalizedScore` | number \| null | NES; null without permutations, `"NaN"` if no null score has the sign of the score |
| `pValue` | number \| null | Permutation p-value |
| `leadingEdge` | string[] \| null | Genes of the set that produce the score |

## Errors

| Code | Message |
|------|---------|
| 1001 | rankedGenes cannot be null |
| 1001 | geneSet cannot be null |
| 1001 | rankedGenes cannot be empty. |
| 1001 | geneSet cannot be empty. |
| 1001 | rankingMetric must have one value per ranked gene. |
| 1001 | permutations cannot be negative. |

## Examples

### Example 1: Set enriched at the top

`{A,B}` at the top of `[A,B,C,D]`:

**Response:**
```json
{ "score": 1.0, "normalizedScore": null, "pValue": null, "leadingEdge": null }
```

### Example 2: Set enriched at the bottom

`{C,D}`:

**Response:**
```json
{ "score": -1.0, "normalizedScore": null, "pValue": null, "leadingEdge": null }
```

## Performance

- **Time Complexity:** O(n log n) for n ranked genes, plus O(n + h log h) per permutation for h set genes
- **Space Complexity:** O(n)

## See Also

- [over_representation_analysis](over_representation_analysis.md) — hypergeometric ORA
- [differential_expression](differential_expression.md) — produce the ranking metric
