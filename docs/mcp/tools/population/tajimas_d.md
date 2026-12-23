# tajimas_d

Compute Tajima's D from k̂, segregating sites, and sample size.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `tajimas_d` |
| **Method ID** | `PopulationGeneticsAnalyzer.CalculateTajimasD` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Computes `D = (k̂ − S/a₁) / √(e₁·S + e₂·S·(S−1))` (Tajima 1989), where k̂ is the average number of pairwise differences (NOT per-site), S is the number of segregating sites, and a₁ = Σ_{i=1}^{n-1} 1/i. D and the P-values are `null` when S = 0 or n < 4 (for n = 2, 3 the variance is identically zero), and `null` if a value would exceed the double range. The P-values are those of pegas `tajima.test`: `2·Φ(−|D|)` and the two-sided probability of the beta distribution fitted on [D_min, D_max] (Tajima 1989). Negative D indicates an excess of rare variants (population expansion / purifying selection); positive D indicates a deficit (balancing selection / contraction).

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs#L415](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs#L415)
- Algorithm doc: [Diversity_Statistics.md](../../../algorithms/Population_Genetics/Diversity_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `averagePairwiseDifferences` | number | Yes | k̂ — average pairwise differences (NOT per-site) |
| `segregatingSites` | integer | Yes | Number of segregating sites S |
| `sampleSize` | integer | Yes | Sample size n (D is defined for n ≥ 4) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `tajimasD` | number \| null | Tajima's D |
| `pValueNormal` | number \| null | P-value, standard normal |
| `pValueBeta` | number \| null | P-value, beta distribution |

## Errors

Negative arguments raise an argument error.

## Examples

### Example 1: Wikipedia example

**User Prompt:**
> Tajima's D for k̂ = 2.0, S = 4, n = 5.

**Expected Tool Call:**
```json
{
  "tool": "tajimas_d",
  "arguments": { "averagePairwiseDifferences": 2.0, "segregatingSites": 4, "sampleSize": 5 }
}
```

**Response:**
```json
{ "tajimasD": 0.273, "pValueNormal": 0.785, "pValueBeta": 0.771 }
```

a₁ = 25/12, S/a₁ ≈ 1.92, d = 0.08, Var ≈ 0.0856 → D ≈ 0.273 (Wikipedia hand-calculation).

### Example 2: Near neutrality (k̂ ≈ S/a₁) → D ≈ 0

**User Prompt:**
> Tajima's D when k̂ equals the Watterson expectation.

**Expected Tool Call:**
```json
{
  "tool": "tajimas_d",
  "arguments": { "averagePairwiseDifferences": 22.2, "segregatingSites": 100, "sampleSize": 50 }
}
```

**Response:**
```json
{ "tajimasD": -0.01996, "pValueNormal": 0.984, "pValueBeta": 0.982 }
```

S/a₁ = 22.323, slightly above k̂ = 22.2, so D is slightly negative.

## Performance

- **Time Complexity:** O(n) (harmonic sums)
- **Space Complexity:** O(1)

## References

- Tajima, F. (1989). Statistical method for testing the neutral mutation hypothesis by DNA polymorphism. *Genetics* 123:585–595.

## See Also

- [diversity_statistics](diversity_statistics.md), [nucleotide_diversity](nucleotide_diversity.md), [wattersons_theta](wattersons_theta.md)
