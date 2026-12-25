# find_significant_taxa

Per-taxon Mann-Whitney U test between two sample groups (taxon absent from a sample = 0): U (larger of U1, U2), z, p-value, Benjamini-Hochberg adjusted p-value and a significance flag, ordered by p-value.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `find_significant_taxa` |
| **Method ID** | `MetagenomicsAnalyzer.FindSignificantTaxa` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Per-taxon Mann-Whitney U test between two groups of samples with Benjamini-Hochberg adjustment. Algorithm: [Significant_Taxa_Detection](../../../algorithms/Metagenomics/Significant_Taxa_Detection.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs#L2079](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs#L2079)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `profiles` | object[] | Yes | Per-sample abundance vectors. |
| `groups` | integer[] | Yes | Group (1 or 2) of each profile, same order. |
| `pThreshold` | number | No | Significance threshold (default 0.05). |
| `alternative` | string | No | "two-sided" (default), "greater" (more abundant in group 1) or "less". |
| `method` | string | No | "auto" (default), "exact" or "asymptotic". |
| `useContinuityCorrection` | boolean | No | Continuity correction of the normal approximation (default true). |
| `useAdjustedPValue` | boolean | No | Judge significance on the adjusted p-value instead of the raw one (default false). |

## Output Schema

| Field | Type |
|-------|------|
| `items[].taxon` | string |
| `items[].u` | number |
| `items[].z` | number |
| `items[].pValue` | number |
| `items[].significant` | boolean |
| `items[].adjustedPValue` | number |

## Errors

Group labels other than 1/2, a missing group, unequal lengths, invalid abundances and duplicate taxon names are rejected.

## Example

**User Prompt:**
> Which taxa differ between my two groups?

**Expected Tool Call:**
```json
{"tool": "find_significant_taxa", "arguments": {"profiles": [{"items": [{"name": "T", "fraction": 19}]}, {"items": [{"name": "T", "fraction": 22}]}, {"items": [{"name": "T", "fraction": 16}]}, {"items": [{"name": "T", "fraction": 29}]}, {"items": [{"name": "T", "fraction": 24}]}, {"items": [{"name": "T", "fraction": 20}]}, {"items": [{"name": "T", "fraction": 11}]}, {"items": [{"name": "T", "fraction": 17}]}, {"items": [{"name": "T", "fraction": 12}]}], "groups": [1, 1, 1, 1, 1, 2, 2, 2, 2]}}
```

**Response:**
```json
{"items": [{"taxon": "T", "u": 17, "z": 1.5921683328090657, "pValue": 0.1111111111111111, "significant": false, "adjustedPValue": 0.1111111111111111}]}
```

Two-sided exact p = 14/126.
