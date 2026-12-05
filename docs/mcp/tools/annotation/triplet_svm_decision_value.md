# triplet_svm_decision_value

libsvm decision value of the authors' Triplet-SVM model (Xue et al. 2005) for a 32-element triplet-feature vector.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `triplet_svm_decision_value` |
| **Method ID** | `MiRnaAnalyzer.TripletSvmDecisionValue` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

libsvm decision value of the authors' own trained Triplet-SVM model (Xue et al. 2005, BMC Bioinformatics 6:310) for a 32-element triplet-feature vector (see [compute_triplet_features](compute_triplet_features.md)): sum_i coef_i*exp(-gamma*||x - sv_i||^2) - rho with the RBF kernel gamma = 16 and rho = 2.74269 (141 support vectors); positive = real pre-miRNA (`isPreMiRna`). Identical to `svm_predict_values` of the package model (checked to 1e-12). Pure arithmetic, no folding.

## Core Documentation Reference

- Source: [MiRnaAnalyzer.TripletSvm.cs#L148](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.TripletSvm.cs#L148)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `features` | array | Yes | The 32 triplet-element frequencies (finite numbers) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `decisionValue` | number | libsvm decision value (positive = pre-miRNA) |
| `isPreMiRna` | boolean | decisionValue > 0 |

## Errors

| Code | Message |
|------|---------|
| 1001 | Features cannot be null or empty |
| 1001 | Expected 32 features. |
| 1001 | features must be finite |

## Examples

### Example 1: Uniform vector (1/32 each)

**Request:**
```json
{"features": "32 x 0.03125"}
```

**Response (abridged):**
```json
{"decisionValue": -3.1988414255639706, "isPreMiRna": false}
```

## See Also

- [compute_triplet_features](compute_triplet_features.md)
- [classify_pre_mirna_triplet_svm](classify_pre_mirna_triplet_svm.md)
