# bmiq_calibrate

Beta-mixture quantile calibration to a gold standard.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bmiq_calibrate` |
| **Method ID** | `EpigeneticsAnalyzer.BmiqCalibrate` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Beta-mixture quantile calibration of one methylation profile to a gold-standard profile of the same probes (Horvath's BMIQcalibration, NORMALIZATION.R, default arguments). Returns the calibrated β-values and the two fitted three-state beta mixtures. For Horvath's 21368-probe gold standard use epigenetic_age with normalizeBmiq.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.Bmiq.cs#L72](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.Bmiq.cs#L72)
- Algorithm: [Epigenetic_Age_Estimation.md](../../../algorithms/Epigenetics/Epigenetic_Age_Estimation.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sampleBeta` | number[] | Yes | β-values of the sample, one per probe, finite |
| `goldStandardBeta` | number[] | Yes | Gold-standard β-values of the same probes in the same order, in [0, 1] |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `beta` | number[] | Calibrated β, input order |
| `goldStandardFit` | object | Three-state mixture of the gold standard |
| `sampleFit` | object | Three-state mixture of the sample |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sample and the gold standard must be non-empty and of equal length |
| 1001 | Every sample β-value must be finite |
| 1001 | Every gold-standard β-value must lie in [0, 1] |
| 1001 | The data do not support the model (InvalidOperationException) |

## Examples

### Example 1: Small profile

**Request:**
```json
{"sampleBeta": [0.03, 0.06, 0.08, 0.11, 0.13, 0.45, 0.52, 0.6, 0.82, 0.86, 0.9, 0.95], "goldStandardBeta": [0.02, 0.04, 0.05, 0.07, 0.1, 0.4, 0.5, 0.62, 0.8, 0.88, 0.93, 0.97]}
```

**Response:**
```json
{"beta": [0.018675937852740583, 0.03967683559271812, 0.05414642582319085, 0.07632336521063521, 0.09136330759321705, 0.41136330759321704, 0.49905769213694073, 0.5992798459011963, 0.8748907687528993, 0.9148907687528993, 0.9377992745587427, 0.9668934682826458], "goldStandardFit": {"a": [3.670348418971311, 15.324970149809424, 17.729589132788988], "b": [61.908778893375896, 14.954355447244216, 2.1240254121979483], "weights": [0.4166666450747865, 0.24777976169393157, 0.33555359323128187]}, "sampleFit": {"a": [4.130976483173397, 56.39256401014709, 8.485861165481442], "b": [46.32982321455395, 57.690239 ...
```

## Performance

- **Time Complexity:** O(n) per EM iteration

## See Also

- [epigenetic_age](epigenetic_age.md)
