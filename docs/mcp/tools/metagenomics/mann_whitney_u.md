# mann_whitney_u

Mann-Whitney U (Wilcoxon rank-sum) test of two independent samples, as scipy.stats.mannwhitneyu: U1, U2, normal score z (|z| for two-sided, signed for one-sided) and p-value.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `mann_whitney_u` |
| **Method ID** | `MetagenomicsAnalyzer.MannWhitneyU` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Mann-Whitney U test of two independent samples with the values of `scipy.stats.mannwhitneyu` (exact or tie-corrected normal approximation; two-sided or one-sided).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs#L2030](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs#L2030)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `group1` | number[] | Yes | First sample (non-empty). |
| `group2` | number[] | Yes | Second sample (non-empty). |
| `alternative` | string | No | "two-sided" (default), "greater" (group1 tends to be larger) or "less". |
| `method` | string | No | "auto" (default: exact when a sample has at most 8 values and there are no ties), "exact" or "asymptotic". |
| `useContinuityCorrection` | boolean | No | Continuity correction of the normal approximation (default true). |

## Output Schema

| Field | Type |
|-------|------|
| `u1` | number |
| `u2` | number |
| `z` | number |
| `pValue` | number |

## Errors

Empty samples and unknown `alternative` / `method` values are rejected.

## Example

**User Prompt:**
> Is the first sample larger than the second?

**Expected Tool Call:**
```json
{"tool": "mann_whitney_u", "arguments": {"group1": [19, 22, 16, 29, 24], "group2": [20, 11, 17, 12], "alternative": "greater"}}
```

**Response:**
```json
{"u1": 17, "u2": 3, "z": 1.5921683328090657, "pValue": 0.05555555555555555}
```

U1 = 17; exact P(U >= 17) = 7/126.
