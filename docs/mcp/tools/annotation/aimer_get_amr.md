# aimer_get_amr

AIMER get_amr (imprinting-like allele-specific methylated regions, Luo et al. 2024).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `aimer_get_amr` |
| **Method ID** | `EpigeneticsAnalyzer.ScoreAimerRegions` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

AIMER get_amr: logistic probability that an extended region is an imprinting-like AMR from its diff score, length, largest CpG count and minor fraction, with optional gene (TSS +/- tssWindow), known imprinted DMR and tissue-specific gene annotation, and removal of regions annotated to excludedTissue. The five logistic coefficients are not published (Luo et al. 2024 names the four predictors only) and must be supplied; results are ordered by decreasing probability.

The five get_amr regression coefficients are not published in the paper or its supplement; they are a required input of `aimer_get_amr`
(no built-in default). The sliding of the 300-bp window and the read-to-bin assignment of `get_bin` are not specified by the paper and are done by
the caller. See the EPIGEN-CHROM-001 Evidence for the exact limits and the comparison with the shipped AIMER 0.1.1 example.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.AlleleSpecificMethylation.cs#L374](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.AlleleSpecificMethylation.cs#L374)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `regions` | array | Yes | Regions of aimer_bin_extension |
| `model` | object | Yes | Logistic coefficients: p = 1/(1+exp(-(intercept + score*Score + length*Length + cpG*MaxCpG + ratio*Ratio))) |
| `genes` | array/null | No (default null) | Optional genes (TSS annotation) |
| `knownDmrs` | array/null | No (default null) | Optional known imprinted DMRs |
| `tissueGenes` | array/null | No (default null) | Optional tissue -> tissue-specific genes (needs genes) |
| `excludedTissue` | string/null | No (default null) | Drop regions annotated to this tissue (needs tissueGenes) |
| `tssWindow` | integer | No (default 3000) | Half-width of the TSS window, bp |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `amrs` | array | AMRs ordered by decreasing probability (region, probability, genes, knownDmrs, tissues) |


## Errors

| Code | Message |
|------|---------|
| 1001 | regions or model is null |
| 1003 | tssWindow is negative |

## Examples

### Example 1: Annotated region with a caller-supplied logistic model

**Request:**
```json
{"regions": [{"chromosome": "chr1", "start": 1000, "end": 1700, "score": 0.96, "maxCpG": 15, "ratio": 0.4875, "binCount": 2}], "model": {"intercept": -1.0, "score": 0, "length": 0.001, "cpG": 0, "ratio": 0}, "genes": [{"name": "Peg10", "chromosome": "chr1", "start": 3000, "end": 4000}], "knownDmrs": [{"chromosome": "chr1", "start": 1500, "end": 1600, "name": "gdmr"}], "tissueGenes": [{"tissue": "Lung", "genes": ["Peg10"]}]}
```

**Response:**
```json
{"amrs": [{"region": {"chromosome": "chr1", "start": 1000, "end": 1700, "score": 0.96, "maxCpG": 15, "ratio": 0.4875, "binCount": 2}, "probability": 0.4255574831883411, "genes": ["Peg10"], "knownDmrs": ["gdmr"], "tissues": ["Lung"]}]}
```

## Performance

- **Time Complexity:** O(iterations * reads) for `aimer_get_bin`; O(bins log bins) for `aimer_bin_extension`; O(regions * (genes + DMRs + tissue genes)) for `aimer_get_amr`

## See Also

- [aimer_bin_extension](aimer_bin_extension.md)
- [predict_imprinted_genes_from_allele_counts](predict_imprinted_genes_from_allele_counts.md)
