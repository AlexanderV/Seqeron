# differential_expression

Two-group differential-expression analysis.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `differential_expression` |
| **Method ID** | `TranscriptomeAnalyzer.AnalyzeDifferentialExpression` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

For each gene, computes the log2 fold change of group2 over group1, a two-sided p-value and a Benjamini-Hochberg
FDR-adjusted p-value across all genes; results are sorted by p-value. A gene is flagged significant when both
`|log2 fold change| ≥ foldChangeThreshold` and `adjustedPValue < pValueThreshold`. Regulation is **Upregulated**
(positive log2FC), **Downregulated** (negative), or **Unchanged**.

| `method` | Input values | Test |
|----------|--------------|------|
| `welch-t` (default) | normalised, linear scale, ≥ 0 | Welch t-test, exact Student t tail (R `t.test`); `pseudocount` in the fold change; p = 1 with fewer than 2 replicates |
| `moderated-t` | log2 scale | empirical Bayes moderated t-test (Smyth 2004, limma `eBayes`); more power with few replicates |
| `moderated-t-trend` | log2 scale, for example log2 counts per million | the same with a prior variance that follows the mean expression (limma-trend, Law et al. 2014) |
| `negative-binomial` | raw read counts, same samples in every gene | DESeq2 model (Love et al. 2014): median-of-ratios, `poscounts` or given size factors, dispersions shrunk towards a parametric or local trend, Wald test, Cook's distance outliers, independent filtering |

The threshold is a filter by default: the adjusted p-value then refers to any change, also a small one. With `alternative: "greaterAbs"` the test itself asks for
a change above the threshold (limma `treat`, DESeq2 `lfcThreshold`), and significance is `adjustedPValue < pValueThreshold` alone. A threshold of 1 is strict for this
test; limma recommends 0.14 to 0.6 (1.1- to 1.5-fold).

## Core Documentation Reference

- Source: [TranscriptomeAnalyzer.cs#L341](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs#L341)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `expressionData` | array | Yes | Per-gene `{ geneId, group1[], group2[] }` |
| `foldChangeThreshold` | number | No | Threshold of the absolute log2 fold change (default 1.0): a filter on the estimates with alternative notZero, otherwise part of the tested hypothesis. |
| `pValueThreshold` | number | No | Adjusted-p-value threshold (default 0.05) |
| `method` | string | No | `welch-t` (default), `moderated-t`, `moderated-t-trend` or `negative-binomial` |
| `pseudocount` | number | No | Added to both group means in the fold change of `welch-t` (default 1, ≥ 0) |
| `foldChangeShrinkage` | string | No | `none` (default), `normal` (Love et al. 2014) or `cauchy` (apeglm, Zhu et al. 2019); only with `negative-binomial`. Replaces the fold changes, also for the threshold, by posterior modes; p-values stay the same |
| `alternative` | string | No | What a significant test shows about the log2 fold change b and the threshold: notZero (default): b differs from 0 and the threshold only filters the estimates; greaterAbs: \|b\| is above the threshold; lessAbs: \|b\| is below it (threshold > 0); greater: b is above it; less: b is below minus the threshold. With moderated-t and moderated-t-trend only notZero and greaterAbs (limma treat), with welch-t only notZero. |
| `sizeFactorMethod` | string | No | Estimation of the size factors of `negative-binomial`: `medianOfRatios` (default; genes with reads in every sample) or `poscounts` (all genes; for sparse data) |
| `sizeFactors` | number[] | No | Known size factors for `negative-binomial`, used instead of estimated ones: the samples of group 1, then those of group 2 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `results[].geneId` | string | Gene identifier |
| `results[].log2FoldChange` | number | log2 fold change (group2 vs group1) |
| `results[].pValue` | number | Raw p-value; `"NaN"` with `negative-binomial` for a gene without reads or with a count outlier |
| `results[].adjustedPValue` | number | BH-adjusted p-value; `"NaN"` also for genes removed by independent filtering |
| `results[].isSignificant` | boolean | Both criteria satisfied |
| `results[].regulation` | string | Upregulated / Downregulated / Unchanged |

## Errors

| Code | Message |
|------|---------|
| 1001 | expressionData cannot be null |
| 1001 | expressionData cannot be empty. |
| 1001 | Expression values must be non-negative and finite (linear scale) |
| 1001 | Unknown method |
| 1001 | Unknown shrinkage, or shrinkage with another method than `negative-binomial` |
| 1001 | Unknown alternative, one that the method does not test, or a tested threshold that is negative (or 0 with `lessAbs`) |
| 1001 | The pseudocount is negative or not finite |
| 1001 | Unknown size-factor method, a size factor that is not positive and finite, the wrong number of them, or size factors with another method than `negative-binomial` |

## Examples

### Example 1: Upregulated gene

GENE1 ~10× higher in group2 → significant, Upregulated.

### Example 2: Downregulated gene

Reversing the groups gives a negative log2 fold change and Downregulated.

## Performance

- **Time Complexity:** O(g · r) for g genes, r replicates (plus O(g log g) BH sort)
- **Space Complexity:** O(g)

## See Also

- [over_representation_analysis](over_representation_analysis.md) — pathway ORA on DE genes
- [enrichment_score](enrichment_score.md) — GSEA enrichment score
