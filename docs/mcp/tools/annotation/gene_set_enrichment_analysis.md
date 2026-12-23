# gene_set_enrichment_analysis

Pre-ranked gene set enrichment analysis (GSEA) of many gene sets.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `gene_set_enrichment_analysis` |
| **Method ID** | `TranscriptomeAnalyzer.PerformGeneSetEnrichmentAnalysis` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Subramanian et al. 2005 (PNAS 102:15545). The genes are sorted by decreasing metric; the enrichment score of a set is the largest deviation of a running sum that rises at its
genes. Gene labels are permuted to normalise the score and to get the p-value, `(1 + null scores at least as extreme) / (1 + null scores)` of the same sign. `adjustedPValue`
is Benjamini-Hochberg (as fgsea); `fdrQValue` is the q-value of GSEA, which pools all sets and needs many of them.

Permuting genes ignores the correlation between genes. The score of a single set: `enrichment_score`.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.cs#L750](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs#L750)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genes` | object[] | Yes | `{ geneId, metric }` of all genes, in any order, e.g. with the log2 fold change. Every gene once. |
| `geneSets` | object[] | Yes | `{ pathwayId, pathwayName, genes }` of every set. |
| `weight` | number | No | Exponent of the metric (default 1; 0 = unweighted). |
| `permutations` | integer | No | Number of permutations (default 1000). |
| `minSize` | integer | No | Smaller sets are skipped (default 15). |
| `maxSize` | integer | No | Larger sets are skipped (default 500). |
| `seed` | integer | No | Random seed (default 1). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `results` | object[] | `{ geneSetId, geneSetName, size, enrichmentScore, normalizedEnrichmentScore, pValue, adjustedPValue, fdrQValue, leadingEdge }` per tested set, in input order. `size` counts genes in the list; `leadingEdge` lists the genes that make the score; the normalised score and the q-value are `"NaN"` when no null score has the sign of the score. |

## Errors

| Code | Message |
|------|---------|
| 1001 | genes or geneSets is null |
| 1002 | A gene occurs twice or a metric is not finite |
| 1003 | permutations or minSize is not positive |

## Example

Two small sets:

```json
{
  "genes": [
    {"geneId": "G0", "metric": 3.1},
    {"geneId": "G1", "metric": 2.4},
    {"geneId": "G2", "metric": 2.0},
    {"geneId": "G3", "metric": 1.2},
    {"geneId": "G4", "metric": 0.9},
    {"geneId": "G5", "metric": 0.5},
    {"geneId": "G6", "metric": -0.1},
    {"geneId": "G7", "metric": -0.4},
    {"geneId": "G8", "metric": -0.8},
    {"geneId": "G9", "metric": -1.5},
    {"geneId": "G10", "metric": -2.2},
    {"geneId": "G11", "metric": -2.9}
  ],
  "geneSets": [
    {"pathwayId": "A", "pathwayName": "top", "genes": ["G0", "G1", "G3", "G6"]},
    {"pathwayId": "B", "pathwayName": "bottom", "genes": ["G2", "G9", "G10", "G11"]}
  ],
  "minSize": 1
}
```

**Response:**
```json
{
  "results": [
    {
      "geneSetId": "A",
      "geneSetName": "top",
      "size": 4,
      "enrichmentScore": 0.8602941176470589,
      "normalizedEnrichmentScore": 1.5764026106407163,
      "pValue": 0.02882882882882883,
      "adjustedPValue": 0.05765765765765766,
      "fdrQValue": 0.025777777777777778,
      "leadingEdge": ["G0", "G1", "G3"]
    },
    {
      "geneSetId": "B",
      "geneSetName": "bottom",
      "size": 4,
      "enrichmentScore": -0.7674418604651163,
      "normalizedEnrichmentScore": -1.4207566440817445,
      "pValue": 0.11627906976744186,
      "adjustedPValue": 0.11627906976744186,
      "fdrQValue": 0.11085714285714286,
      "leadingEdge": ["G9", "G10", "G11"]
    }
  ]
}
```

Over all 495 sets of four genes the exact p-values are 0.0444 and 0.1067.

## References

- [TranscriptomeAnalyzer.PerformGeneSetEnrichmentAnalysis](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs#L750)
- [Differential_Expression.md](../../../algorithms/Transcriptome/Differential_Expression.md)
