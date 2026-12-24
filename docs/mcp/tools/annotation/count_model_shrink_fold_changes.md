# count_model_shrink_fold_changes

Shrink the log2 fold changes of a count model for ranking and plots.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `count_model_shrink_fold_changes` |
| **Method ID** | `TranscriptomeAnalyzer.CountModel.ShrinkFoldChanges` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Posterior mode of one coefficient or contrast of the model of `count_model_wald_test` under a prior centred on 0 whose width is estimated from all genes. Genes with few reads
or a large dispersion move most. `cauchy` is the prior of apeglm (Zhu et al. 2019, Bioinformatics 35:2084) and keeps large fold changes; `normal` is that of Love et
al. 2014. Also returned: the probability that the sign is wrong and its cumulative mean, the s-value. The p-values of the Wald test do not change.

A contrast of two levels, neither of which is the reference, needs no second fit with another reference: the reference does not matter for `normal`, and for `cauchy` moves the result by less than about 1 % of its posterior deviation.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.CountDesigns.cs#L600](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.CountDesigns.cs#L600)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genes` | object[] | Yes | `{ geneId, counts, weights?, normalizationFactors? }`: raw (not normalised) read counts, in the order of the samples of the design. Give all genes, since they share the dispersion trend. `weights`: weight of every count in the likelihood (≥ 0; only the ratios within a gene matter), e.g. of zero-inflated single-cell data. `normalizationFactors`: factor of every sample for this gene, e.g. for GC content or transcript length, used instead of size factors. Both for all genes or for none. |
| `design` | object | Yes | Design. Either `{ variables }`, an additive model with intercept: `{ name, levels, reference? }` for a factor (one level per sample; reference defaults to the alphabetically first level) or `{ name, values }` for a numeric covariate; or `{ coefficientNames, matrix }` with one row per sample. |
| `coefficient` | string | No | Coefficient to shrink, e.g. `condition_trt_vs_ctl`. Give either this or `contrast`. |
| `prior` | string | No | `cauchy` (default) or `normal`. |
| `handleOutliers` | boolean | No | Detect count outliers by Cook's distance; needs groups of three or more replicates (default true). |
| `sizeFactorMethod` | string | No | Estimation of the size factors: `medianOfRatios` (default; genes with reads in every sample) or `poscounts` (all genes; for sparse data). |
| `sizeFactors` | number[] | No | Known size factor of every sample, used instead of estimated ones. |
| `contrast` | object | No | Contrast to shrink instead of a coefficient: `{ factor, numerator, denominator }`, `{ coefficient }` or `{ weights }`; exactly one form. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `priorScale` | number \| "NaN" | Scale of the prior, in log2 units; `"NaN"` when no gene has reads. |
| `results` | object[] | `{ geneId, log2FoldChange, posteriorDeviation, falseSignRate, sValue }` per gene; `"NaN"` for a gene without reads. |

## Errors

| Code | Message |
|------|---------|
| 1001 | genes or design is null, or genes is empty |
| 1002 | Neither or both of variables and matrix are given, or a variable has both or none of levels and values |
| 1003 | A gene has a count for too few or too many samples |
| 1004 | The design does not have full rank, or has as many coefficients as samples |
| 1005 | The coefficient, contrast or prior is unknown; both or neither of `coefficient` and `contrast` are given; or prior `normal` for a contrast of several coefficients of a matrix design |
| 1006 | Unknown size-factor method; a size factor is not positive and finite, or their number differs from the samples; sizeFactors and normalizationFactors are both given; every gene has a sample without reads (use poscounts) |
| 1007 | `weights` or `normalizationFactors` are given for some genes only, have the wrong length, or are negative (factors: or 0) or not finite |

## Example

Two groups:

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
  "design": {"variables": [{"name": "condition", "levels": ["ctl", "ctl", "ctl", "trt", "trt", "trt"], "reference": "ctl"}]},
  "coefficient": "condition_trt_vs_ctl"
}
```

**Response:**
```json
{
  "priorScale": 0.8864094291130633,
  "results": [
    {
      "geneId": "g1",
      "log2FoldChange": 1.615440349130988,
      "posteriorDeviation": 0.2094637962076092,
      "falseSignRate": 6.18019656156108e-15,
      "sValue": 3.09009828078054e-15
    },
    {
      "geneId": "g2",
      "log2FoldChange": -0.07115680547416516,
      "posteriorDeviation": 0.11553577568523526,
      "falseSignRate": 0.2689850560842541,
      "sValue": 0.0896616853614201
    },
    {
      "geneId": "g3",
      "log2FoldChange": 0.011052120663537272,
      "posteriorDeviation": 0.1531270027642543,
      "falseSignRate": 0.47123085443494,
      "sValue": 0.2989432606138554
    },
    {
      "geneId": "g4",
      "log2FoldChange": 0.014670162465427718,
      "posteriorDeviation": 0.06698475440103474,
      "falseSignRate": 0.41332210931041535,
      "sValue": 0.21138017922553037
    },
    {
      "geneId": "g5",
      "log2FoldChange": -0.062015015209964316,
      "posteriorDeviation": 0.3010313843321024,
      "falseSignRate": 0.41839214716412876,
      "sValue": 0.24588217388196343
    },
    {
      "geneId": "g6",
      "log2FoldChange": -1.9183616736690696,
      "posteriorDeviation": 0.12726357342811012,
      "falseSignRate": 1.2019681959520694e-51,
      "sValue": 1.2019681959520694e-51
    },
    {
      "geneId": "g7",
      "log2FoldChange": 0.040902505466144906,
      "posteriorDeviation": 0.12793589338106082,
      "falseSignRate": 0.37459373073297614,
      "sValue": 0.16089469670430911
    },
    {
      "geneId": "g8",
      "log2FoldChange": 0.013025597986942448,
      "posteriorDeviation": 0.0942190299764594,
      "falseSignRate": 0.44502218718412245,
      "sValue": 0.2743307472108433
    }
  ]
}
```

## References

- [TranscriptomeAnalyzer.CountModel.ShrinkFoldChanges](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.CountDesigns.cs#L600)
- [Differential_Expression.md](../../../algorithms/Transcriptome/Differential_Expression.md)
