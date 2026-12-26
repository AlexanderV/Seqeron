# predict_imprinted_genes_from_allele_counts

Allelic-DMR imprinting test from read counts.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `predict_imprinted_genes_from_allele_counts` |
| **Method ID** | `EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Test allele-specific methylation from read counts: two-sided Fisher exact test per gene, Benjamini-Hochberg over all genes; report genes with q < maxQValue and |maternal - paternal fraction| > minDifference (defaults 0.001 and 0.20, Akbari et al. 2022). imprintingScore is |Δ|; parentalOrigin the more methylated allele.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L1429](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1429)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genes` | object[] | Yes | Per-gene methylated / unmethylated read counts of the maternal and paternal alleles |
| `maxQValue` | number | No | q-value cutoff in (0, 1], strict (default 0.001) |
| `minDifference` | number | No | Minimum \|Δ\| in [0, 1], strict (default 0.2) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `imprinted` | object[] | Genes passing q and |Δ| cut-offs |

## Errors

| Code | Message |
|------|---------|
| 1001 | Read counts must be non-negative |
| 1001 | maxQValue must lie in (0, 1] |
| 1001 | minDifference must lie in [0, 1] |

## Examples

### Example 1: One allelic gene

**Request:**
```json
{"genes": [{"geneId": "G1", "start": 0, "end": 10, "maternalMethylated": 90, "maternalUnmethylated": 10, "paternalMethylated": 10, "paternalUnmethylated": 90}]}
```

**Response:**
```json
{"imprinted": [{"geneId": "G1", "start": 0, "end": 10, "imprintingScore": 0.8, "parentalOrigin": "Maternal", "hasDMR": true, "pValue": 6.69917528422386e-33, "qValue": 6.69917528422386e-33}]}
```

## Performance

- **Time Complexity:** O(genes * coverage)

## See Also

- [predict_imprinted_genes](predict_imprinted_genes.md)
- [fisher_exact_test](fisher_exact_test.md)
