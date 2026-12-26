# normalize_methylation_coverage

Normalize methylation coverage between samples.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `normalize_methylation_coverage` |
| **Method ID** | `EpigeneticsAnalyzer.NormalizeCoverage` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

methylKit normalizeCoverage: scales every sample's coverage by max(x)/x, x = the sample's median (default) or mean coverage, rounding with R's round-half-to-even; methylated and unmethylated counts are rescaled and rounded separately, and a returned site carries coverage = methylated' + unmethylated'.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.DmrCoverage.cs#L64](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.DmrCoverage.cs#L64)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `samples` | array of arrays | Yes | One site list per sample |
| `method` | string | No | `median` (default) or `mean` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `samples` | array of arrays | Normalised site list per input sample, in input order |

## Errors

| Code | Message |
|------|---------|
| 1001 | method must be one of: 'median', 'mean' |
| 1001 | site level outside [0,1] or negative coverage |

## Examples

### Example 1: Two single-site samples, median coverage 2 and 3: sc.fac 1.5 and 1; the first site becomes C = round(1.5) = 2, T = 2

**Request:**
```json
{"samples": [[{"position": 0, "type": "CpG", "context": "CG", "methylationLevel": 0.5, "coverage": 2, "reverseStrand": false}], [{"position": 0, "type": "CpG", "context": "CG", "methylationLevel": 0.6666666666666666, "coverage": 3, "reverseStrand": false}]]}
```

**Response:**
```json
{"samples": [[{"position": 0, "type": "CpG", "context": "CG", "methylationLevel": 0.5, "coverage": 4, "reverseStrand": false}], [{"position": 0, "type": "CpG", "context": "CG", "methylationLevel": 0.6666666666666666, "coverage": 3, "reverseStrand": false}]]}
```

## Performance

- **Time Complexity:** O(n log n)

## See Also

- [filter_methylation_by_coverage](filter_methylation_by_coverage.md)
- [find_dmrs](find_dmrs.md)
