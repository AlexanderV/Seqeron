# calculate_size_factors

Size factor of every sample: median of ratios, or `poscounts` for sparse data.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `calculate_size_factors` |
| **Method ID** | `TranscriptomeAnalyzer.CalculateSizeFactors` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Median over the genes of count / geometric mean over the samples (Anders & Huber 2010, Genome Biol 11:R106; DESeq2). Divide the counts of a sample by its
factor. By default only genes with reads in every sample are used. The count-model tools compute these factors themselves.

`poscounts` (DESeq2) is for sparse data such as metagenomes or single cells, where hardly any gene has reads in every sample: the logarithms of the positive counts of
a gene are summed and divided by the number of all samples, the median runs over the genes with reads in the sample, and the factors are scaled to a geometric mean of 1.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.Normalization.cs#L34](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.Normalization.cs#L34)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | number[][] | Yes | Raw counts, one list per sample, genes in the same order. |
| `method` | string | No | `medianOfRatios` (default; genes with reads in every sample) or `poscounts` (all genes). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sizeFactors` | number[] | Factor of every sample, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | samples is null |
| 1002 | Samples differ in length, or a count is negative or not finite |
| 1003 | Every gene has a sample without reads (`medianOfRatios`), or a sample has no reads (`poscounts`) |
| 1004 | Unknown method |

## Example

Second sample twice as deep:

```json
{"samples": [[10, 20, 30, 0, 50], [20, 40, 6000, 7, 100]]}
```

**Response:**
```json
{"sizeFactors": [0.7071067811865474, 1.4142135623730951]}
```

The factors are sqrt(1/2) and sqrt(2); the third gene is an outlier, the fourth is not used.

## References

- [TranscriptomeAnalyzer.CalculateSizeFactors](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.Normalization.cs#L34)
- [Expression_Quantification.md](../../../algorithms/Transcriptome/Expression_Quantification.md)
