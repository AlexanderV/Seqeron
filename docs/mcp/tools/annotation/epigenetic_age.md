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

Estimate DNA-methylation age from β-values at clock CpGs. model 'custom' (default): caller table, anti.trafo(intercept + Σ coef·β) (Horvath inverse calibration), missing CpGs skipped; 'custom_linear': the same without the transform (PhenoAge style). Embedded published clocks: 'horvath2013' (353 CpG multi-tissue), 'skin_blood' (Horvath 2018, 391 CpG), 'phenoage' (Levine 2018 DNAm PhenoAge, 513 CpG), 'hannum' (Hannum 2013, 71 CpG), 'weidner' (Weidner 2014, 3 CpG; the third CpG is the array probe cg17861230, the paper used a pyrosequenced neighbour), 'vidal_bralo' (Vidal-Bralo 2016, 8 CpG), 'lin' (Lin 2016, 99 CpG), 'pedbe' (McEwen 2019 buccal, 94 CpG, anti.trafo); for them missing (absent or NaN) CpGs are imputed by default (Horvath 2013: its gold standard; the others: Sesame 450K medians as in biolearn; referenceSet 'sesame_epic' selects the Sesame EPIC medians for EPIC-array data). DNAm telomere length, GrimAge, DunedinPACE and the Zhang 2019 elastic net are separate tools.

The Horvath inverse calibration (`adult.age = 20`) is

```
antiTransform(x) = (1 + 20)·exp(x) − 1        for x < 0
antiTransform(x) = (1 + 20)·x + 20            for x ≥ 0
```

The wrapper delegates to the library clocks (`CalculateEpigeneticAge`, `CalculateSkinBloodAge`, `CalculatePhenoAge`);
clinical Phenotypic Age is the separate tool [phenotypic_age](phenotypic_age.md). See
[Epigenetic_Age_Estimation](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md).

With `normalizeBmiq` the profile is first calibrated as in Horvath's calculator (`EpigeneticsAnalyzer.NormalizeBmiq`):
it is taken on the 21,368 gold-standard probes (a missing probe takes its gold-standard value; 3000 or more missing is
an error; other probes are ignored) and each sample is beta-mixture quantile calibrated to that gold standard.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L1627](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1627)
- Inverse transform: [EpigeneticsAnalyzer.cs#L1818](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1818)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `methylationAtClockCpGs` | object | Yes | Methylation values at clock CpGs (CpG ID → methylation 0..1) |
| `coefficients` | object or null | No | Clock coefficients (CpG ID → coefficient); required for model 'custom' / 'custom_linear', not allowed for the embedded clocks |
| `intercept` | number | No | Model intercept added to the weighted sum (custom models only) |
| `normalizeBmiq` | boolean | No | BMIQ-calibrate the whole profile to the gold standard of Horvath's calculator first (supply the whole array; fewer than 3000 of its 21368 probes may be missing); 'custom' and 'horvath2013' only |
| `model` | string | No | 'custom' (default), 'custom_linear', 'horvath2013', 'skin_blood', 'phenoage', 'hannum', 'weidner', 'vidal_bralo', 'lin' or 'pedbe' |
| `missingCpGHandling` | string or null | No | Missing clock CpGs: 'ImputeReferenceMeans', 'Throw' or 'Skip' (= β 0, not a published procedure); default 'Skip' for custom models, 'ImputeReferenceMeans' for embedded clocks |
| `referenceMeans` | object or null | No | Reference mean β per CpG for imputation (overrides referenceSet) |
| `referenceSet` | string | No | Built-in imputation reference: 'clock' (default: the clock's own default), 'sesame450k' (Sesame 450K medians, as biolearn) or 'sesame_epic' (Sesame EPIC blood medians, for EPIC-array data) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `age` | number | Estimated DNAm age in years |

## Errors

| Code | Message |
|------|---------|
| 1001 | Methylation map cannot be null or empty |
| 1001 | model 'custom' / 'custom_linear' needs a coefficient table |
| 1001 | Embedded clocks do not take coefficients or an intercept |
| 1001 | normalizeBmiq applies only to custom and horvath2013 |
| 1001 | Unknown model, missingCpGHandling or referenceSet |
| 1001 | 3000 or more gold-standard probes are missing (normalizeBmiq) |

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

### Example 3: Embedded Horvath 2013 clock

**Request:**
```json
{"methylationAtClockCpGs": {"cg00864867": 1.0}, "model": "horvath2013"}
```

**Response:**
```json
{"age": 68.81566182397744}
```

## Performance

- **Time Complexity:** O(k + clock CpGs) for k supplied CpGs
- **Space Complexity:** O(1)

## See Also

- [methylation_profile](methylation_profile.md) — aggregate methylation levels
- [methylation_from_bisulfite](methylation_from_bisulfite.md) — per-CpG methylation from reads
