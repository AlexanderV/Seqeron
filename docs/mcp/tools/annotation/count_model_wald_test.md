# count_model_wald_test

Differential expression from raw counts with any design (Wald test).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `count_model_wald_test` |
| **Method ID** | `TranscriptomeAnalyzer.CountModel.WaldTest` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Negative binomial generalised linear model of DESeq2 (Love et al. 2014, Genome Biol 15:550): size factors, dispersions shrunk to a trend, and the Wald test of
one contrast. The design may hold batches and other covariates, more than two groups, or be a matrix. The model is fitted on every call. Differences from the DESeq2
program are listed in [Differential_Expression.md](../../../algorithms/Transcriptome/Differential_Expression.md).

Contrasts: `{ factor, numerator, denominator }` compares two levels; `{ coefficient }` tests one coefficient, e.g. a covariate; `{ weights }` any
combination in the order of `coefficientNames`. Two groups without covariates: `differential_expression` with method `negative-binomial`.

To find genes that change by more than a given amount, set the threshold and `alternative: "greaterAbs"` (DESeq2 `lfcThreshold` and `altHypothesis`). With the
default the adjusted p-value refers to any change, also a small one.

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.CountDesigns.cs#L485](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.CountDesigns.cs#L485)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genes` | object[] | Yes | `{ geneId, counts, weights?, normalizationFactors? }`: raw (not normalised) read counts, in the order of the samples of the design. Give all genes, since they share the dispersion trend. `weights`: weight of every count in the likelihood (≥ 0; only the ratios within a gene matter), e.g. of zero-inflated single-cell data. `normalizationFactors`: factor of every sample for this gene, e.g. for GC content or transcript length, used instead of size factors. Both for all genes or for none. |
| `design` | object | Yes | Design. Either `{ variables }`, an additive model with intercept: `{ name, levels, reference? }` for a factor (one level per sample; reference defaults to the alphabetically first level) or `{ name, values }` for a numeric covariate; or `{ coefficientNames, matrix }` with one row per sample. |
| `contrast` | object | Yes | `{ factor, numerator, denominator }`, `{ coefficient }` or `{ weights }`; exactly one form. |
| `alpha` | number | No | Threshold of the adjusted p-value and target of the independent filtering (default 0.05). |
| `log2FoldChangeThreshold` | number | No | Threshold of the absolute log2 fold change (default 0): a filter on the estimates with alternative notZero, otherwise part of the tested hypothesis. |
| `independentFiltering` | boolean | No | Leave genes with low mean counts out of the multiple-testing correction where that gives more significant genes (default true). |
| `handleOutliers` | boolean | No | Detect count outliers by Cook's distance; needs groups of three or more replicates (default true). |
| `alternative` | string | No | What a significant test shows about the log2 fold change b and the threshold: notZero (default): b differs from 0 and the threshold only filters the estimates; greaterAbs: \|b\| is above the threshold; lessAbs: \|b\| is below it (threshold > 0); greater: b is above it; less: b is below minus the threshold. |
| `sizeFactorMethod` | string | No | Estimation of the size factors: `medianOfRatios` (default; genes with reads in every sample) or `poscounts` (all genes; for sparse data). |
| `sizeFactors` | number[] | No | Known size factor of every sample, used instead of estimated ones. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `coefficientNames` | string[] | Coefficients of the model: `Intercept`, `name_level_vs_reference`, covariate names. |
| `results` | object[] | `{ geneId, baseMean, log2FoldChange, standardError, dispersion, pValue, adjustedPValue, isSignificant, regulation }` per gene. p-values are `"NaN"` for a gene without reads, an outlier, or (adjusted only) a gene filtered out. `regulation` is `Upregulated`, `Downregulated` or `Unchanged`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | genes or design is null, or genes is empty |
| 1002 | Neither or both of variables and matrix are given, or a variable has both or none of levels and values |
| 1003 | A gene has a count for too few or too many samples |
| 1004 | The design does not have full rank, or has as many coefficients as samples |
| 1005 | The contrast is missing, ambiguous, or names an unknown factor, level or coefficient |
| 1006 | Unknown alternative, or a tested threshold that is negative (or 0 with `lessAbs`) |
| 1007 | Unknown size-factor method; a size factor is not positive and finite, or their number differs from the samples; sizeFactors and normalizationFactors are both given; every gene has a sample without reads (use poscounts) |
| 1008 | `weights` or `normalizationFactors` are given for some genes only, have the wrong length, or are negative (factors: or 0) or not finite |

## Example

Two groups in two batches:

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
  "contrast": {"factor": "condition", "numerator": "trt", "denominator": "ctl"}
}
```

**Response:**
```json
{
  "coefficientNames": ["Intercept", "batch_y_vs_x", "condition_trt_vs_ctl"],
  "results": [
    {
      "geneId": "g1",
      "baseMean": 43.60632677830315,
      "log2FoldChange": 1.637326664041595,
      "standardError": 0.21806118451869821,
      "dispersion": 1.0000000366867273e-08,
      "pValue": 5.977882318529088e-14,
      "adjustedPValue": 2.3911529274116353e-13,
      "isSignificant": true,
      "regulation": "Upregulated"
    },
    {
      "geneId": "g2",
      "baseMean": 100.847271620752,
      "log2FoldChange": -0.07846595094146139,
      "standardError": 0.1240332686028879,
      "dispersion": 1.0000002979436893e-08,
      "pValue": 0.526981693995602,
      "adjustedPValue": 0.8521635048797922,
      "isSignificant": false,
      "regulation": "Downregulated"
    },
    {
      "geneId": "g3",
      "baseMean": 55.767339020425084,
      "log2FoldChange": 0.03886759852705547,
      "standardError": 0.1666522119416374,
      "dispersion": 1.0000000391297048e-08,
      "pValue": 0.8155860583590869,
      "adjustedPValue": 0.8521635048797922,
      "isSignificant": false,
      "regulation": "Upregulated"
    },
    {
      "geneId": "g4",
      "baseMean": 306.87694757074104,
      "log2FoldChange": 0.025657602165030366,
      "standardError": 0.07110594506307828,
      "dispersion": 1.000000442664984e-08,
      "pValue": 0.7182218665231742,
      "adjustedPValue": 0.8521635048797922,
      "isSignificant": false,
      "regulation": "Upregulated"
    },
    {
      "geneId": "g5",
      "baseMean": 11.875119451300536,
      "log2FoldChange": -0.13840910810696938,
      "standardError": 0.36141217080247856,
      "dispersion": 1.000000006475494e-08,
      "pValue": 0.7017438768461111,
      "adjustedPValue": 0.8521635048797922,
      "isSignificant": false,
      "regulation": "Downregulated"
    },
    {
      "geneId": "g6",
      "baseMean": 129.52533394791854,
      "log2FoldChange": -1.9543819012240888,
      "standardError": 0.13206082757997203,
      "dispersion": 1.0000002174991962e-08,
      "pValue": 1.484472247616296e-49,
      "adjustedPValue": 1.1875777980930369e-48,
      "isSignificant": true,
      "regulation": "Downregulated"
    },
    {
      "geneId": "g7",
      "baseMean": 81.5402121240626,
      "log2FoldChange": 0.025702312116433104,
      "standardError": 0.1379185243494162,
      "dispersion": 1.0000000615946904e-08,
      "pValue": 0.8521635048797922,
      "adjustedPValue": 0.8521635048797922,
      "isSignificant": false,
      "regulation": "Upregulated"
    },
    {
      "geneId": "g8",
      "baseMean": 153.36240505524572,
      "log2FoldChange": 0.02001982190476091,
      "standardError": 0.10058672053842602,
      "dispersion": 1.0000001221765609e-08,
      "pValue": 0.8422389125668026,
      "adjustedPValue": 0.8521635048797922,
      "isSignificant": false,
      "regulation": "Upregulated"
    }
  ]
}
```

`g1` rises and `g6` falls.

## References

- [TranscriptomeAnalyzer.CountModel.WaldTest](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.CountDesigns.cs#L485)
- [Differential_Expression.md](../../../algorithms/Transcriptome/Differential_Expression.md)
