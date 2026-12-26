# find_length_biased_pathway_enrichment

GOseq (Young et al. 2010) pathway over-representation correcting for gene-length (or other) selection bias, as the R package goseq: monotone spline probability weighting function over the gene universe, then Wallenius noncentral hypergeometric (default), weighted resampling or plain hypergeometric test per pathway. Returns over- and under-representation p-values and the adjusted over-representation p-value (default BH).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `find_length_biased_pathway_enrichment` |
| **Method ID** | `MetagenomicsAnalyzer.FindPathwayEnrichmentLengthBiased` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

GOseq (Young et al. 2010) over-representation analysis over caller-supplied pathways and gene lengths. Algorithm: [Pathway_Enrichment_ORA](../../../algorithms/Metagenomics/Pathway_Enrichment_ORA.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.LengthBias.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.LengthBias.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `selectedGenes` | string[] | Yes | Selected genes of interest (e.g. differentially abundant); ids absent from geneLengths are ignored. |
| `pathways` | object[] | Yes | Pathways (pathway id + member gene ids; unique ids). |
| `geneLengths` | object[] | Yes | The whole assayed gene universe with each gene's length or other bias value (null when unknown); unique ids. |
| `method` | string | No | "wallenius" (default), "sampling" or "hypergeometric" (ignores length). |
| `useGenesWithoutCategory` | boolean | No | Keep genes without any pathway in the null population (goseq use_genes_without_cat, default false). |
| `replicates` | integer | No | Random gene sets for "sampling" (default 2000). |
| `seed` | integer | No | Seed for "sampling" (default 1). |
| `pAdjustMethod` | string | No | Adjustment, R p.adjust names: "BH" (default), "bonferroni", "holm", "hochberg", "hommel", "BY" or "none". |

## Output Schema

| Field | Type |
|-------|------|
| `items[].pathway` | string |
| `items[].overlap` | number |
| `items[].pathwaySize` | number |
| `items[].querySize` | number |
| `items[].backgroundSize` | number |
| `items[].pValue` | number |
| `items[].underRepresentedPValue` | number |
| `items[].adjustedPValue` | number |

`pValue` is goseq's `over_represented_pvalue`; pathways without any universe gene are not listed.

## Errors

A duplicate pathway id or gene, an unknown `method` / `pAdjustMethod`, a negative length, too few distinct lengths for the 6 spline knots, or a non-positive `replicates` is rejected.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `replicates` or `seed` with a method other than sampling.

## Example

**User Prompt:**
> Twelve genes of length 100 to 1200; g1, g3, g5, g7, g9 and g11 changed. Which pathway is over-represented, allowing for length bias?

**Expected Tool Call:**
```json
{"tool": "find_length_biased_pathway_enrichment", "arguments": {"selectedGenes": ["g1", "g3", "g5", "g7", "g9", "g11"], "pathways": [{"pathwayId": "P", "genes": ["g1", "g2", "g3", "g4", "g5"]}, {"pathwayId": "Q", "genes": ["g6", "g7", "g8", "g10", "g12"]}], "geneLengths": [{"gene": "g1", "length": 100}, {"gene": "g2", "length": 200}, {"gene": "g3", "length": 300}, {"gene": "g4", "length": 400}, {"gene": "g5", "length": 500}, {"gene": "g6", "length": 600}, {"gene": "g7", "length": 700}, {"gene": "g8", "length": 800}, {"gene": "g9", "length": 900}, {"gene": "g10", "length": 1000}, {"gene": "g11", "length": 1100}, {"gene": "g12", "length": 1200}], "useGenesWithoutCategory": true}}
```

**Response:**
```json
{"items": [{"pathway": "P", "overlap": 3, "pathwaySize": 5, "querySize": 6, "backgroundSize": 12, "pValue": 0.6212921542823345, "underRepresentedPValue": 0.8059311191993375, "adjustedPValue": 0.9877104772956478}, {"pathway": "Q", "overlap": 1, "pathwaySize": 5, "querySize": 6, "backgroundSize": 12, "pValue": 0.9877104772956478, "underRepresentedPValue": 0.1631920745272244, "adjustedPValue": 0.9877104772956478}]}
```
