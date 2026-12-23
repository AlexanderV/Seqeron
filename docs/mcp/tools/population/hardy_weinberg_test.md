# hardy_weinberg_test

Test Hardy-Weinberg equilibrium for a biallelic variant.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `hardy_weinberg_test` |
| **Method ID** | `PopulationGeneticsAnalyzer.TestHardyWeinberg` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

From observed genotype counts AA/Aa/aa, estimates the allele frequency `p = (2·AA + Aa)/(2n)`, computes the HWE-expected counts `p²n`, `2pqn`, `q²n` and Pearson's chi-square statistic. The p-value is chosen by `method`: the chi-square upper tail with 1 degree of freedom (default), the exact test of Wigginton et al. (2005), or its mid-p variant (both as PLINK `--hardy [midp]`). The variant is reported `inEquilibrium` when the p-value is ≥ the significance level (default 0.05). A zero-sample input returns χ² = 0 and p-value = 1 (0.5 for `midp`).

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)
- Algorithm doc: [Hardy_Weinberg_Test.md](../../../algorithms/Population_Genetics/Hardy_Weinberg_Test.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variantId` | string | Yes | Variant identifier (echoed in result) |
| `observedHomozygousMajor` | integer | Yes | Observed homozygous-AA count |
| `observedHeterozygous` | integer | Yes | Observed heterozygous-Aa count |
| `observedHomozygousMinor` | integer | Yes | Observed homozygous-aa count |
| `significanceLevel` | number | No | Significance level α in [0, 1] (default 0.05) |
| `method` | string | No | `chisquare` (default), `exact` or `midp` (case-insensitive) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variantId` | string | Echoed variant id |
| `observedHomozygousMajor` / `observedHeterozygous` / `observedHomozygousMinor` | integer | Echoed observed counts |
| `expectedHomozygousMajor` / `expectedHeterozygous` / `expectedHomozygousMinor` | number | HWE-expected counts (p²n, 2pqn, q²n) |
| `chiSquare` | number | Chi-square statistic |
| `pValue` | number | P-value of the selected method |
| `inEquilibrium` | boolean | True iff pValue ≥ significanceLevel |

## Errors

A negative count, a significance level outside [0, 1] or an unknown `method` is an error. Zero samples is not an error.

## Examples

### Example 1: Ford's scarlet tiger moth data (in equilibrium)

**User Prompt:**
> Test HWE for Ford's moth counts: 1469 AA, 138 Aa, 5 aa.

**Expected Tool Call:**
```json
{
  "tool": "hardy_weinberg_test",
  "arguments": { "variantId": "FORD_MOTH", "observedHomozygousMajor": 1469, "observedHeterozygous": 138, "observedHomozygousMinor": 5 }
}
```

**Response (key fields):**
```json
{
  "expectedHomozygousMajor": 1467.40,
  "expectedHeterozygous": 141.21,
  "expectedHomozygousMinor": 3.40,
  "chiSquare": 0.8309,
  "inEquilibrium": true
}
```

χ² ≈ 0.83 < 3.841 (α = 0.05, 1 df) → population is in Hardy-Weinberg equilibrium.

### Example 2: Excess heterozygotes (deviates from HWE)

**User Prompt:**
> Test HWE for 10 AA, 80 Aa, 10 aa.

**Expected Tool Call:**
```json
{
  "tool": "hardy_weinberg_test",
  "arguments": { "variantId": "EXCESS_HET", "observedHomozygousMajor": 10, "observedHeterozygous": 80, "observedHomozygousMinor": 10 }
}
```

**Response (key fields):**
```json
{
  "expectedHomozygousMajor": 25.0,
  "expectedHeterozygous": 50.0,
  "expectedHomozygousMinor": 25.0,
  "chiSquare": 36.0,
  "inEquilibrium": false
}
```

χ² = (10−25)²/25 + (80−50)²/50 + (10−25)²/25 = 9 + 18 + 9 = 36 → rejects HWE.

## Performance

- **Time Complexity:** O(1) for `chisquare`; at most O(minor-allele count) for `exact` / `midp`
- **Space Complexity:** O(1)

## References

- Hardy, G. H. (1908); Weinberg, W. (1908).
- Wigginton, J. E., Cutler, D. J., Abecasis, G. R. (2005). *Am J Hum Genet* 76:887-893.
- Ford, E. B. (1971). *Ecological Genetics* (scarlet tiger moth dataset).
- Wikipedia contributors. [Hardy–Weinberg principle](https://en.wikipedia.org/wiki/Hardy%E2%80%93Weinberg_principle).

## See Also

- [allele_frequencies](allele_frequencies.md)
- [hardy_weinberg_x_test](hardy_weinberg_x_test.md) — X-chromosomal markers
- [hardy_weinberg_multiallelic_test](hardy_weinberg_multiallelic_test.md) — more than two alleles
