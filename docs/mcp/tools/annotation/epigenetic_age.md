# epigenetic_age

Estimate epigenetic age (Horvath-clock-style) from methylation at clock CpGs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `epigenetic_age` |
| **Method ID** | `EpigeneticsAnalyzer.CalculateEpigeneticAge` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Computes a Horvath (2013) epigenetic-clock age estimate. The linear predictor is
`intercept + Σ coef_i · β_i` over the CpGs shared by the supplied methylation β-values and coefficient
table (CpGs absent from either side contribute nothing). The predictor is mapped to years with the Horvath
inverse calibration `F⁻¹` (`adult.age = 20`):

```
antiTransform(x) = (1 + 20)·exp(x) − 1        for x < 0
antiTransform(x) = (1 + 20)·x + 20            for x ≥ 0
```

The caller provides the published clock coefficient table, keeping the wrapper independent of any specific
built-in clock. The wrapper delegates to the caller-table overload
`CalculateEpigeneticAge(methylation, coefficients, intercept)`, which is a sparse dot product: a clock CpG without a
methylation value contributes 0 (`ClockMissingCpGHandling.Skip`), so supply a complete profile for a published clock.
The embedded clocks with reference missing-CpG handling (Horvath 2013 353-CpG with gold-standard imputation,
Horvath 2018 skin & blood, Levine 2018 PhenoAge, clinical Phenotypic Age) are C# API only
(`CalculateEpigeneticAge(methylation)`, `CalculateSkinBloodAge`, `CalculatePhenoAge`, `CalculatePhenotypicAge`);
see [Epigenetic_Age_Estimation](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md).

With `normalizeBmiq` the profile is first calibrated as in Horvath's calculator (`EpigeneticsAnalyzer.NormalizeBmiq`):
it is taken on the 21,368 gold-standard probes (a missing probe takes its gold-standard value; 3000 or more missing is
an error; other probes are ignored) and each sample is beta-mixture quantile calibrated to that gold standard.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L1672](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1672)
- Inverse transform: [EpigeneticsAnalyzer.cs#L1788](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1788)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `methylationAtClockCpGs` | object | Yes | CpG ID → methylation β-value (0..1) |
| `coefficients` | object | Yes | CpG ID → clock coefficient |
| `intercept` | number | No | Model intercept (default 0.0) |
| `normalizeBmiq` | boolean | No | BMIQ-calibrate the profile first (default false); supply the whole array |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `age` | number | Estimated DNAm age in years |

## Errors

| Code | Message |
|------|---------|
| 1001 | Methylation map cannot be null or empty |
| 1001 | Clock coefficient table cannot be null or empty |
| 1001 | 3000 or more gold-standard probes are missing (`normalizeBmiq`) |

## Examples

### Example 1: Positive linear predictor

With intercept 0.5 and predictor 0.5 + 1.0·0.5 + 2.0·0.25 = 1.5:

**Response:**
```json
{ "age": 51.5 }
```

`(1 + 20)·1.5 + 20 = 51.5`.

### Example 2: Negative predictor

Predictor −1.0 uses the exponential branch:

**Response:**
```json
{ "age": 6.7254682646002895 }
```

`(1 + 20)·exp(−1) − 1 ≈ 6.7255`.

## Performance

- **Time Complexity:** O(k) for k supplied CpGs
- **Space Complexity:** O(1)

## See Also

- [methylation_profile](methylation_profile.md) — aggregate methylation levels
- [methylation_from_bisulfite](methylation_from_bisulfite.md) — per-CpG methylation from reads
