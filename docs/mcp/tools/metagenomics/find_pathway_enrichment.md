# find_pathway_enrichment

Hypergeometric over-representation analysis of a query gene set over pathways: per pathway P(X >= overlap), the adjusted p-value (R p.adjust method, default BH) and the Storey q-value (qvalue). Pathways without a query gene are not tested (adjustedPValue and qValue 1) unless correctOverAllPathways. qValue is null when qvalue cannot estimate pi0.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `find_pathway_enrichment` |
| **Method ID** | `MetagenomicsAnalyzer.FindPathwayEnrichment` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Hypergeometric over-representation analysis of a gene set over caller-supplied pathways, with `p.adjust` adjusted p-values and Storey q-values. Algorithm: [Pathway_Enrichment_ORA](../../../algorithms/Metagenomics/Pathway_Enrichment_ORA.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.cs#L1724](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.cs#L1724)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `queryGenes` | string[] | Yes | Query gene ids (compared case-sensitively). |
| `pathways` | object[] | Yes | Pathways (pathway id + member gene ids; unique ids). |
| `backgroundGenes` | string[] | No | Background gene universe; omitted or empty = the union of all pathway members. |
| `minPathwaySize` | integer | No | Smallest pathway size (within the background) reported (default 0; clusterProfiler uses 10). |
| `maxPathwaySize` | integer | No | Largest pathway size reported (default unlimited; clusterProfiler uses 500). |
| `restrictBackgroundToAnnotated` | boolean | No | Intersect a supplied background with the annotated genes, as clusterProfiler enricher (default false). |
| `correctOverAllPathways` | boolean | No | Correct over every reported pathway, also those without a query gene, as GOATOOLS (default false). |
| `pAdjustMethod` | string | No | Adjustment, R p.adjust names: "BH" (default), "bonferroni", "holm", "hochberg", "hommel", "BY" or "none". |
| `pi0Method` | string | No | pi0 of the q-values: "fixed" (lambda = 0.05, clusterProfiler; default), "smoother" (qvalue default) or "bootstrap". |

## Output Schema

| Field | Type |
|-------|------|
| `items[].pathway` | string |
| `items[].overlap` | number |
| `items[].pathwaySize` | number |
| `items[].querySize` | number |
| `items[].backgroundSize` | number |
| `items[].pValue` | number |
| `items[].adjustedPValue` | number |
| `items[].qValue` | number |

## Errors

A pathway id that occurs twice, or an unknown `pAdjustMethod` / `pi0Method`, is rejected.

## Example

**User Prompt:**
> Which pathways are over-represented in genes g0, g1, g2 and g4?

**Expected Tool Call:**
```json
{"tool": "find_pathway_enrichment", "arguments": {"queryGenes": ["g0", "g1", "g2", "g4"], "pathways": [{"pathwayId": "A", "genes": ["g0", "g1", "g2", "g3"]}, {"pathwayId": "B", "genes": ["g4", "g5", "g6", "g7", "g8", "g9", "g10", "g11"]}], "backgroundGenes": ["g0", "g1", "g2", "g3", "g4", "g5", "g6", "g7", "g8", "g9", "g10", "g11"]}}
```

**Response:**
```json
{"items": [{"pathway": "A", "overlap": 3, "pathwaySize": 4, "querySize": 4, "backgroundSize": 12, "pValue": 0.0666666666666667, "adjustedPValue": 0.1333333333333334, "qValue": 0.1333333333333334}, {"pathway": "B", "overlap": 1, "pathwaySize": 8, "querySize": 4, "backgroundSize": 12, "pValue": 0.997979797979798, "adjustedPValue": 0.997979797979798, "qValue": 0.997979797979798}]}
```

N = 12, n = 4. A: P(X >= 3) = 33/495, adjusted 2/15; B: P(X >= 1) = 494/495. Both p-values exceed 0.05, so pi0 = 1 and the q-values equal the BH values. `qValue` is omitted when it cannot be estimated.
