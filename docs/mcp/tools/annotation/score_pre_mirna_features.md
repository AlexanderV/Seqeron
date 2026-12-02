# score_pre_mirna_features

Evaluate the in-repo pre-miRNA logistic model on supplied features (freeEnergy, amfe, mfei, gcContent, pairedFraction).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `score_pre_mirna_features` |
| **Method ID** | `MiRnaAnalyzer.ScorePreMiRnaFeatures` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Evaluates the bundled in-repo ridge-logistic pre-miRNA model (the model behind [classify_pre_mirna](classify_pre_mirna.md); not a published classifier) on feature values you supply and returns P(natural) in [0, 1]. The model uses exactly five features: `freeEnergy` (kcal/mol), `amfe` (100*|dG|/length), `mfei` (Zhang 2006), `gcContent` (fraction 0..1) and `pairedFraction` (2*bp/length, 0..1). `classify_pre_mirna` returns these as its `features`, so `score_pre_mirna_features(classify.features)` equals `classify.naturalProbability`; a separate feature-extraction tool is therefore not provided. Pure arithmetic, no folding.

## Core Documentation Reference

- Source: [MiRnaAnalyzer.cs#L3646](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MiRnaAnalyzer.cs#L3646)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `freeEnergy` | number | Yes | MFE free energy (kcal/mol; finite) |
| `amfe` | number | Yes | Adjusted MFE = 100*|dG|/length (finite, >= 0) |
| `mfei` | number | Yes | MFEI = AMFE/(G+C)% (finite, >= 0) |
| `gcContent` | number | Yes | G+C content as a fraction in [0, 1] |
| `pairedFraction` | number | Yes | Fraction of nucleotides paired, 2*bp/length, in [0, 1] |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `naturalProbability` | number | P(natural pre-miRNA) in [0, 1] |

## Errors

| Code | Message |
|------|---------|
| 1001 | freeEnergy must be finite |
| 1001 | amfe must be a finite value >= 0 |
| 1001 | mfei must be a finite value >= 0 |
| 1001 | gcContent must be in [0, 1] |
| 1001 | pairedFraction must be in [0, 1] |

## Examples

### Example 1: Weak, unpaired, low-MFEI features score as background

**Request:**
```json
{"freeEnergy": -5.0, "amfe": 7.0, "mfei": 0.15, "gcContent": 0.45, "pairedFraction": 0.2}
```

**Response (abridged):**
```json
{"naturalProbability": "< 0.5"}
```

## See Also

- [classify_pre_mirna](classify_pre_mirna.md)
- [assess_hairpin_by_mfe](assess_hairpin_by_mfe.md)
