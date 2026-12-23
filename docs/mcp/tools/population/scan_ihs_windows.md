# scan_ihs_windows

Proportion of SNPs with extreme |iHS| in consecutive non-overlapping windows of SNPs (Voight et al. 2006).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `scan_ihs_windows` |
| **Method ID** | `PopulationGeneticsAnalyzer.ScanForSelection(standardizedScores, windowSize, extremeThreshold)` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

SNPs must be in genomic order. `null` (no score) entries are skipped before the windows are cut; the last window may hold fewer SNPs than `windowSize`. A SNP is extreme when `|iHS| > extremeThreshold`.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `standardizedScores` | number \| null[] | Yes | Standardized iHS per SNP in genomic order. |
| `windowSize` | integer | No | Scored SNPs per window (default 50). |
| `extremeThreshold` | number | No | Extreme |iHS| threshold (default 2). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `windows` | object[] |  |

## Errors

| Code | Message |
|------|---------|
| 2001 | Window size must be at least 1. |
| 2002 | Threshold must be a finite number >= 0. |

## Examples

### Windows of two SNPs

**Tool Call:**
```json
{"tool": "scan_ihs_windows", "arguments": {"standardizedScores": [2.5, null, 0.1, -3.0, 1.0, 2.0], "windowSize": 2}}
```

**Response:**
```json
{"windows": [{"windowIndex": 0, "snpCount": 2, "extremeCount": 1, "proportionExtreme": 0.5}, {"windowIndex": 1, "snpCount": 2, "extremeCount": 1, "proportionExtreme": 0.5}, {"windowIndex": 2, "snpCount": 1, "extremeCount": 0, "proportionExtreme": 0.0}]}
```

The null SNP is skipped; 2.0 is not above the threshold.

## See Also

- [standardize_ihs](standardize_ihs.md)
- [scan_selection_signals](scan_selection_signals.md)
