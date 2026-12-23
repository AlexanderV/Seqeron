# count_model_likelihood_ratio_test

Likelihood-ratio test of a count model against a reduced design.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `count_model_likelihood_ratio_test` |
| **Method ID** | `TranscriptomeAnalyzer.CountModel.LikelihoodRatioTest` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Tests all coefficients that `reducedDesign` leaves out at once, e.g. any difference between more than two groups or over time, with the model of
`count_model_wald_test` (DESeq2 `nbinomLRT`). Twice the difference in log-likelihood follows a chi-square distribution with one degree of freedom per
coefficient left out. It says that something differs, not what: follow with `count_model_wald_test` for single contrasts.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.CountDesigns.cs#L543](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.CountDesigns.cs#L543)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genes` | object[] | Yes | `{ geneId, counts, weights?, normalizationFactors? }`: raw (not normalised) read counts, in the order of the samples of the design. Give all genes, since they share the dispersion trend. `weights`: weight of every count in the likelihood (≥ 0; only the ratios within a gene matter), e.g. of zero-inflated single-cell data. `normalizationFactors`: factor of every sample for this gene, e.g. for GC content or transcript length, used instead of size factors. Both for all genes or for none. |
| `design` | object | Yes | Design. Either `{ variables }`, an additive model with intercept: `{ name, levels, reference? }` for a factor (one level per sample; reference defaults to the alphabetically first level) or `{ name, values }` for a numeric covariate; or `{ coefficientNames, matrix }` with one row per sample. |
| `reducedDesign` | object | No | Reduced design in the same form; must be nested in the full one (default: the intercept alone). |
| `alpha` | number | No | Threshold of the adjusted p-value and target of the independent filtering (default 0.05). |
| `independentFiltering` | boolean | No | Leave genes with low mean counts out of the multiple-testing correction where that gives more significant genes (default true). |
| `handleOutliers` | boolean | No | Detect count outliers by Cook's distance; needs groups of three or more replicates (default true). |
| `sizeFactorMethod` | string | No | Estimation of the size factors: `medianOfRatios` (default; genes with reads in every sample) or `poscounts` (all genes; for sparse data). |
| `sizeFactors` | number[] | No | Known size factor of every sample, used instead of estimated ones. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `coefficientNames` | string[] | Coefficients of the full model. |
| `reducedCoefficientNames` | string[] | Coefficients of the reduced model. |
| `results` | object[] | `{ geneId, baseMean, dispersion, statistic, pValue, adjustedPValue, isSignificant }` per gene; `"NaN"` as in `count_model_wald_test`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | genes or design is null, or genes is empty |
| 1002 | Neither or both of variables and matrix are given, or a variable has both or none of levels and values |
| 1003 | A gene has a count for too few or too many samples |
| 1004 | The design does not have full rank, or has as many coefficients as samples |
| 1005 | The reduced design is not nested in the full design |
| 1006 | Unknown size-factor method; a size factor is not positive and finite, or their number differs from the samples; sizeFactors and normalizationFactors are both given; every gene has a sample without reads (use poscounts) |
| 1007 | `weights` or `normalizationFactors` are given for some genes only, have the wrong length, or are negative (factors: or 0) or not finite |

## Example

Condition, given the batch:

```json
{
  "genes": [
    {"geneId": "g1", "counts": [20, 24, 18, 60, 75, 66]},
    {"geneId": "g2", "counts": [100, 90, 115, 95, 104, 99]},
    {"geneId": "g3", "counts": [55, 61, 48, 50, 57, 63]},
    {"geneId": "g4", "counts": [300, 280, 320, 310, 295, 330]},
    {"geneId": "g5", "counts": [12, 9, 15, 11, 14, 10]},
    {"geneId": "g6", "counts": [210, 190, 205, 60, 48, 55]},
    {"geneId": "g7", "counts": [80, 85, 72, 78, 90, 83]},
    {"geneId": "g8", "counts": [150, 160, 140, 155, 149, 163]}
  ],
  "design": {
    "variables": [
      {"name": "batch", "levels": ["x", "y", "y", "x", "x", "y"]},
      {"name": "condition", "levels": ["ctl", "ctl", "ctl", "trt", "trt", "trt"]}
    ]
  },
  "reducedDesign": {"variables": [{"name": "batch", "levels": ["x", "y", "y", "x", "x", "y"]}]}
}
```

**Response:**
```json
{
  "coefficientNames": ["Intercept", "batch_y_vs_x", "condition_trt_vs_ctl"],
  "reducedCoefficientNames": ["Intercept", "batch_y_vs_x"],
  "results": [
    {
      "geneId": "g1",
      "baseMean": 43.60632677830315,
      "dispersion": 1.0000000366867273e-08,
      "statistic": 64.71944182649577,
      "pValue": 8.635856248338266e-16,
      "adjustedPValue": 3.4543424993353066e-15,
      "isSignificant": true
    },
    {
      "geneId": "g2",
      "baseMean": 100.847271620752,
      "dispersion": 1.0000002979436893e-08,
      "statistic": 0.4002438726483888,
      "pValue": 0.5269633377653269,
      "adjustedPValue": 0.8521542690299739,
      "isSignificant": false
    },
    {
      "geneId": "g3",
      "baseMean": 55.767339020425084,
      "dispersion": 1.0000000391297048e-08,
      "statistic": 0.05439871105409111,
      "pValue": 0.8155786863646182,
      "adjustedPValue": 0.8521542690299739,
      "isSignificant": false
    },
    {
      "geneId": "g4",
      "baseMean": 306.87694757074104,
      "dispersion": 1.000000442664984e-08,
      "statistic": 0.1302120712098258,
      "pValue": 0.7182122575128423,
      "adjustedPValue": 0.8521542690299739,
      "isSignificant": false
    },
    {
      "geneId": "g5",
      "baseMean": 11.875119451300536,
      "dispersion": 1.000000006475494e-08,
      "statistic": 0.1466620106531593,
      "pValue": 0.7017458901096079,
      "adjustedPValue": 0.8521542690299739,
      "isSignificant": false
    },
    {
      "geneId": "g6",
      "baseMean": 129.52533394791854,
      "dispersion": 1.0000002174991962e-08,
      "statistic": 262.000364706666,
      "pValue": 6.287683979958816e-59,
      "adjustedPValue": 5.0301471839670526e-58,
      "isSignificant": true
    },
    {
      "geneId": "g7",
      "baseMean": 81.5402121240626,
      "dispersion": 1.0000000615946904e-08,
      "statistic": 0.03473394220418413,
      "pValue": 0.8521542690299739,
      "adjustedPValue": 0.8521542690299739,
      "isSignificant": false
    },
    {
      "geneId": "g8",
      "baseMean": 153.36240505524572,
      "dispersion": 1.0000001221765609e-08,
      "statistic": 0.039615304313883826,
      "pValue": 0.8422346330939384,
      "adjustedPValue": 0.8521542690299739,
      "isSignificant": false
    }
  ]
}
```

## References

- [TranscriptomeAnalyzer.CountModel.LikelihoodRatioTest](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.CountDesigns.cs#L543)
- [Differential_Expression.md](../../../algorithms/Transcriptome/Differential_Expression.md)
