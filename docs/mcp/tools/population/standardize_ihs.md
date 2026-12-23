# standardize_ihs

Standardize unstandardized iHS values within derived-allele-frequency bins (Voight et al. 2006).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `standardize_ihs` |
| **Method ID** | `PopulationGeneticsAnalyzer.StandardizeIHS` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

`(x - mean) / SD` over the SNPs whose derived allele frequency falls in the same of `binCount` equal-width bins over [0, 1] (sample SD, N - 1, as rehh `ihh2ihs`). A `null` input stays `null` and does not enter the bin statistics; a SNP alone in its bin, or in a bin without spread, is `null`.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `scores` | object[] | Yes | One entry per SNP. |
| `binCount` | integer | No | Number of frequency bins (default 20). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `standardized` | number \| null[] | Aligned with the input. |

## Errors

| Code | Message |
|------|---------|
| 2001 | Bin count must be at least 1. |
| 2002 | Derived allele frequency must be in [0, 1]. |
| 2003 | A score entry cannot be null. |

## Examples

### One bin of three, one lone SNP

**Tool Call:**
```json
{"tool": "standardize_ihs", "arguments": {"scores": [{"unstandardized": 0.5, "derivedAlleleFrequency": 0.52}, {"unstandardized": 1.5, "derivedAlleleFrequency": 0.52}, {"unstandardized": 2.5, "derivedAlleleFrequency": 0.52}, {"unstandardized": 1.0, "derivedAlleleFrequency": 0.9}]}}
```

**Response:**
```json
{"standardized": [-1.0, 0.0, 1.0, null]}
```

Bin mean 1.5, sample SD 1; the SNP at frequency 0.9 is alone in its bin.

## See Also

- [ihs_from_haplotypes](ihs_from_haplotypes.md)
- [scan_ihs_windows](scan_ihs_windows.md)
