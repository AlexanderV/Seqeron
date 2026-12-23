# hardy_weinberg_multiallelic_test

Exact Hardy-Weinberg equilibrium test for a marker with any number of alleles.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `hardy_weinberg_multiallelic_test` |
| **Method ID** | `PopulationGeneticsAnalyzer.TestHardyWeinbergMultiallelic` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Conditional on the allele counts of N diploid genotypes, a genotype table has probability `N! ∏n_a! 2^H / (∏n_ij! (2N)!)` (H = number of heterozygotes; Louis & Dempster 1987). The p-value is the total probability of the tables no more probable than the observed one. `exact` enumerates all tables; `montecarlo` estimates the same value from random pairings of the alleles (Guo & Thompson 1992). With `maleAlleleCounts` the marker is X-chromosomal: males are hemizygous and the null hypothesis also requires equal allele frequencies in the sexes (Graffelman & Weir). The number of tables grows quickly with sample size and allele number: when it exceeds `maxTables` the exact test fails and `montecarlo` is the alternative.

Work budgets (a call above them fails): `maxTables` ≤ 200,000,000; the exact enumeration takes at most 2·10⁹ allele-pair steps (relevant for thousands of alleles, where one table alone takes millions); `montecarlo` needs `permutations × (2N + k) ≤ 10⁹` (N diploid individuals, k observed alleles, a male counting as one allele), so the default 100,000 permutations cover about N ≤ 4,999 and larger samples need fewer permutations.

`genotypeCounts` is lower-triangular: for alleles A, B, C it is `[[AA], [AB, BB], [AC, BC, CC]]`.

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)
- Algorithm doc: [Hardy_Weinberg_Test.md](../../../algorithms/Population_Genetics/Hardy_Weinberg_Test.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variantId` | string | Yes | Variant identifier |
| `genotypeCounts` | integer[][] | Yes | Lower-triangular genotype counts (females for an X marker) |
| `maleAlleleCounts` | integer[] | No | Males per allele (X markers) |
| `significanceLevel` | number | No | α (default 0.05) |
| `method` | string | No | `exact` (default) or `montecarlo` |
| `permutations` | integer | No | Monte Carlo replicates (default 100000, max 10000000; `permutations × (2N + k)` ≤ 10⁹) |
| `seed` | integer | No | Monte Carlo seed (default 1) |
| `maxTables` | integer | No | Exact enumeration limit (default 20000000, max 200000000) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `alleleCounts` | integer[] | Allele counts in input order |
| `females`, `males` | integer | Individuals |
| `sampleProbability` | number | Probability of the observed table |
| `pValue`, `midPValue` | number | P-value and mid-p (pValue − sampleProbability/2) |
| `chiSquare`, `degreesOfFreedom`, `chiSquarePValue` | number | Asymptotic test: df = k(k−1)/2, or k(k+1)/2 − 1 with both sexes |
| `method` | string | `exact` or `montecarlo` |
| `evaluations` | integer | Tables enumerated or permutations drawn |
| `standardError` | number | Monte Carlo standard error (0 for exact) |
| `inEquilibrium` | boolean | pValue ≥ significanceLevel |

## Errors

Negative counts, a non-triangular table, male counts of another length, an unknown `method`, an exact test that would exceed `maxTables` or the step budget, or a Monte Carlo run above the work budget.

## Examples

### Example 1: Three alleles (R HWTriExact p = 0.8430811)

**Expected Tool Call:**
```json
{ "tool": "hardy_weinberg_multiallelic_test", "arguments": {"variantId": "TRI", "genotypeCounts": [[20], [31, 15], [26, 28, 12]]} }
```

**Response (key fields):**
```json
{ "pValue": 0.843081, "midPValue": 0.841693, "chiSquare": 0.73211, "evaluations": 43690, "inEquilibrium": true }
```

### Example 2: Three alleles on the X chromosome (R HWTriExact p = 0.7206685)

**Expected Tool Call:**
```json
{ "tool": "hardy_weinberg_multiallelic_test", "arguments": {"variantId": "X_TRI", "genotypeCounts": [[5], [6, 3], [2, 4, 2]], "maleAlleleCounts": [7, 5, 3]} }
```

**Response (key fields):**
```json
{ "pValue": 0.720669, "midPValue": 0.720075, "chiSquare": 2.45353, "evaluations": 20746, "inEquilibrium": true }
```

## Performance

- **Time Complexity:** exact: proportional to the number of tables; Monte Carlo: permutations × alleles
- **Space Complexity:** exact: O(k²) for k alleles (the size of the input table); Monte Carlo: O(N + k²), k ≤ 2048

## References

- Louis, E. J., Dempster, E. R. (1987). *Biometrics* 43:805-811.
- Guo, S. W., Thompson, E. A. (1992). *Biometrics* 48:361-372.
- Graffelman, J., Weir, B. S. (2016). *Heredity* 116:558-568.

## See Also

- [hardy_weinberg_test](hardy_weinberg_test.md), [hardy_weinberg_x_test](hardy_weinberg_x_test.md)
