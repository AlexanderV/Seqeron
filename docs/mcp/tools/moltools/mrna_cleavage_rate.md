# mrna_cleavage_rate

In-solution cleavage rate and half-life from AUP.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_cleavage_rate` |
| **Method ID** | `MrnaStability.EstimateCleavageRatePerMinute` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

First-order hydrolysis rate of an RNA, k = k_unpaired x N x AUP, half-life ln2 / k (Wayment-Steele 2021, eq. 7): longer RNAs degrade faster in proportion to length and structure (smaller AUP) slows hydrolysis. Give k_unpaired (per nucleotide per minute) or the name of one of the six published in-solution conditions of Table 1 (cold chain, cold chain SAM RNA, cold chain pKa shifted, temperature excursion, manufacturing IVT, physiological), whose k_unpaired is derived from the printed rows; the list is returned. Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaStability.cs#L418](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaStability.cs#L418)
- Algorithm doc: [Mrna_Stability](../../../algorithms/MolTools/Mrna_Stability.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `length` | integer | Yes | Number of nucleotides (>= 0). |
| `aup` | number | Yes | Average unpaired probability, 0..1. |
| `k_unpaired_per_nt_per_min` | number | No | Cleavage constant of an unpaired nucleotide, per nt per minute (>= 0). Omit when condition is given. |
| `condition` | string | No | Name of a published condition (case-insensitive substring match of the Table 1 names). Omit when k_unpaired_per_nt_per_min is given. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `kCleavagePerMinute` | number | k = k_unpaired x N x AUP (min^-1). |
| `halfLifeMinutes` | number|null | ln2 / k; null when k = 0. |
| `halfLifeDays` | number|null | Half-life in days; null when k = 0. |
| `kUnpairedPerNtPerMin` | number | The constant used. |
| `condition` | string|null | Name of the published condition, if one was used. |
| `publishedConditions` | object[] | The six Table 1 conditions with their derived k_unpaired. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Provide exactly one of k_unpaired_per_nt_per_min or condition / unknown condition. |
| 1003 | length < 0, aup outside [0, 1] or k < 0. |

## Examples

### Example 1

**User Prompt:**
> What is the in-solution half-life of a 4000-nt mRNA with AUP 0.4 in the cold chain?

**Expected Tool Call:**
```json
{"tool": "mrna_cleavage_rate", "arguments": {"length": 4000, "aup": 0.4, "condition": "cold chain"}}
```

**Response (abridged):**
```json
{"kCleavagePerMinute": 5.1e-07, "condition": "cold chain"}
```

## Performance

- **Time Complexity:** Constant time.

## See Also

- [mrna_unpaired_profile](mrna_unpaired_profile.md)
- [mrna_stability_assess](mrna_stability_assess.md)
