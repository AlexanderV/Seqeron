# diff_meth_per_chromosome

methylKit diffMethPerChr.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `diff_meth_per_chromosome` |
| **Method ID** | `EpigeneticsAnalyzer.DiffMethPerChromosome` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

methylKit diffMethPerChr: per chromosome the number and percentage of hyper-methylated (q < cutoff and meth.diff >= methCutoff) and hypo-methylated (q < cutoff and meth.diff <= -methCutoff) sites, plus the totals over all sites; chromosomes ordered by their numeric part, others last.

Equals methylKit diffMethPerChr numbers and percentages for five cut-off sets.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MethylationQc.cs#L184](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MethylationQc.cs#L184)
- Algorithm: [Differentially_Methylated_Regions.md](../../../algorithms/Epigenetics/Differentially_Methylated_Regions.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sites` | array of object | Yes | Sites of a calculateDiffMeth result |
| `qvalueCutoff` | number | No | q-value cut-off (strict) |
| `methCutoff` | number | No | Methylation difference cut-off in percent points (inclusive) |
| `keepEmptyChromosomes` | boolean | No | List chromosomes without hyper / hypo sites |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `perChromosome` | array of object |  |
| `numberHyper` | integer |  |
| `percentHyper` | number |  |
| `numberHypo` | integer |  |
| `percentHypo` | number |  |

## Errors

| Code | Message |
|------|---------|

## Examples

### Example 1: Six sites on three chromosomes, q < 0.01 and difference >= 25

**Request:**
```json
{"sites": [{"chromosome": "chr1", "start": 10, "end": 10, "qvalue": 0.001, "methDiff": 40, "pValue": 0.0005, "strand": "+"}, {"chromosome": "chr1", "start": 20, "end": 20, "qvalue": 0.005, "methDiff": -30, "pValue": 0.0025, "strand": "+"}, {"chromosome": "chr1", "start": 30, "end": 30, "qvalue": 0.5, "methDiff": 60, "pValue": 0.25, "strand": "+"}, {"chromosome": "chr2", "start": 10, "end": 10, "qvalue": 0.002, "methDiff": 26, "pValue": 0.001, "strand": "+"}, {"chromosome": "chr2", "start": 20, "end": 20, "qvalue": 0.003, "methDiff": -10, "pValue": 0.0015, "strand": "+"}, {"chromosome": "chr10", "start": 5, "end": 5, "qvalue": 0.0001, "methDiff": -90, "pValue": 5e-05, "strand": "+"}], "qvalueCutoff": 0.01, "methCutoff": 25}
```

**Response:**
```json
{"perChromosome": [{"chromosome": "chr1", "numberHyper": 1, "percentHyper": 33.333333333333336, "numberHypo": 1, "percentHypo": 33.333333333333336}, {"chromosome": "chr2", "numberHyper": 1, "percentHyper": 50, "numberHypo": 0, "percentHypo": 0}, {"chromosome": "chr10", "numberHyper": 0, "percentHyper": 0, "numberHypo": 1, "percentHypo": 100}], "numberHyper": 2, "percentHyper": 33.333333333333336, "numberHypo": 2, "percentHypo": 33.333333333333336}
```

## Performance

Single call; no external data except the embedded tables.
