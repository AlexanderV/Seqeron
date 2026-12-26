# fisher_exact_test

Fisher's exact test of a 2x2 table.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `fisher_exact_test` |
| **Method ID** | `EpigeneticsAnalyzer.FisherExactProbability` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Fisher's exact test of a 2x2 count table [[a, b], [c, d]] (e.g. methylated/unmethylated reads of two samples): the hypergeometric probability of the observed table and the two-sided p-value (as R fisher.test).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L980](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L980)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `a` | integer | Yes | Row 1, column 1 count |
| `b` | integer | Yes | Row 1, column 2 count |
| `c` | integer | Yes | Row 2, column 1 count |
| `d` | integer | Yes | Row 2, column 2 count |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `tableProbability` | number | Hypergeometric probability of the observed table |
| `twoSidedPValue` | number | Two-sided p-value (R fisher.test) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Counts must be non-negative |

## Examples

### Example 1: Wikipedia table

**Request:**
```json
{"a": 1, "b": 9, "c": 11, "d": 3}
```

**Response:**
```json
{"tableProbability": 0.0013460761879122267, "twoSidedPValue": 0.002759456185220099}
```

## Performance

- **Time Complexity:** O(min margin)

## See Also

- [find_dmrs](find_dmrs.md)
- [predict_imprinted_genes_from_allele_counts](predict_imprinted_genes_from_allele_counts.md)
