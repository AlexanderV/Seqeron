# calculate_tmm_factors

TMM normalisation factor of every sample.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `calculate_tmm_factors` |
| **Method ID** | `TranscriptomeAnalyzer.CalculateTmmFactors` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Trimmed mean of M-values (Robinson & Oshlack 2010, Genome Biol 11:R25), as edgeR `calcNormFactors`. The effective library size of a sample is its number of
reads times its factor. The factors correct for RNA composition only, not for depth, and their product is 1.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.Normalization.cs#L159](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.Normalization.cs#L159)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | number[][] | Yes | Raw counts, one list per sample, genes in the same order. |
| `referenceSample` | integer | No | Index of the sample the others are compared with (default: the one with the upper quartile closest to the mean). |
| `logRatioTrim` | number | No | Fraction of the genes left out at each end of the log ratios (default 0.3). |
| `sumTrim` | number | No | Fraction left out at each end of the mean expression (default 0.05). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `factors` | number[] | Factor of every sample, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | samples is null |
| 1002 | Samples differ in length, a count is negative or not finite, or a sample has no reads |
| 1003 | referenceSample or a trim fraction is out of range |

## Example

Two genes only in the first sample:

```json
{"samples": [[100, 100, 100, 100, 100, 100, 400, 400], [200, 200, 200, 200, 200, 200, 0, 0]]}
```

**Response:**
```json
{"factors": [0.6546536707079771, 1.5275252316519468]}
```

The six common genes take 600 of 1400 reads in sample 1 and all 1200 in sample 2. With the factors both effective library sizes give them the same abundance.

## References

- [TranscriptomeAnalyzer.CalculateTmmFactors](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.Normalization.cs#L159)
- [Expression_Quantification.md](../../../algorithms/Transcriptome/Expression_Quantification.md)
