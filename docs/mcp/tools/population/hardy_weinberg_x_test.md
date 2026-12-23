# hardy_weinberg_x_test

Hardy-Weinberg equilibrium test for a biallelic X-chromosomal marker.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Population |
| **Tool Name** | `hardy_weinberg_x_test` |
| **Method ID** | `PopulationGeneticsAnalyzer.TestHardyWeinbergXLinked` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Males are hemizygous (counted by their allele, A or B), females carry AA, AB or BB. The test of Graffelman & Weir (2016) uses both sexes; its null hypothesis is Hardy-Weinberg proportions in females and equal allele frequencies in the two sexes. `exact` (default) sums the probabilities of all tables, conditional on the allele counts and the numbers of each sex, that are no more probable than the observed one; `midp` subtracts half of the observed table's probability; `chisquare` refers the Pearson statistic to χ² with 2 degrees of freedom (1 when there are no males). Values agree with R `HardyWeinberg::HWExact(x.linked=TRUE)` and `HWChisq(x.linked=TRUE, cc=0)`. With no observations the exact p-value is 1 (0.5 for `midp`).

## Core Documentation Reference

- Source: [PopulationGeneticsAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Population/PopulationGeneticsAnalyzer.cs)
- Algorithm doc: [Hardy_Weinberg_Test.md](../../../algorithms/Population_Genetics/Hardy_Weinberg_Test.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variantId` | string | Yes | Variant identifier |
| `maleA` | integer | Yes | Males carrying allele A |
| `maleB` | integer | Yes | Males carrying allele B |
| `femaleAA` | integer | Yes | AA females |
| `femaleAB` | integer | Yes | Heterozygous (AB) females |
| `femaleBB` | integer | Yes | BB females |
| `significanceLevel` | number | No | α in [0, 1] (default 0.05) |
| `method` | string | No | `exact` (default), `midp` or `chisquare` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variantId`, `maleA`, `maleB`, `femaleAA`, `femaleAB`, `femaleBB` | string / integer | Echo of the input |
| `expectedMaleA` … `expectedFemaleBB` | number | Expected counts under the null hypothesis |
| `maleAlleleFrequency`, `femaleAlleleFrequency` | number \| null | Frequency of A per sex |
| `chiSquare` | number | Pearson statistic |
| `pValue` | number | P-value of the selected method |
| `inEquilibrium` | boolean | pValue ≥ significanceLevel |

## Errors

A negative count, a significance level outside [0, 1] or an unknown `method` is an error.

## Examples

### Example 1: Exact test

**Expected Tool Call:**
```json
{
  "tool": "hardy_weinberg_x_test",
  "arguments": {"variantId": "X_SNP", "maleA": 399, "maleB": 205, "femaleAA": 230, "femaleAB": 314, "femaleBB": 97}
}
```

**Response (key fields):**
```json
{ "maleAlleleFrequency": 0.6606, "femaleAlleleFrequency": 0.60374, "chiSquare": 5.97701, "pValue": 0.049125, "inEquilibrium": false }
```

## Performance

- **Time Complexity:** proportional to the number of tables with non-negligible probability (not the whole support)
- **Space Complexity:** O(1)

## References

- Graffelman, J., Weir, B. S. (2016). Testing for Hardy-Weinberg equilibrium at biallelic genetic markers on the X chromosome. *Heredity* 116:558-568.

## See Also

- [hardy_weinberg_test](hardy_weinberg_test.md)
