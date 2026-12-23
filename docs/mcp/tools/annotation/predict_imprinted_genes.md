# predict_imprinted_genes

Predict imprinted genes from allele-specific methylation differences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `predict_imprinted_genes` |
| **Method ID** | `EpigeneticsAnalyzer.PredictImprintedGenes` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Flags candidate imprinted genes with an allelic-methylation-difference screen: a gene is reported when the absolute
difference between its maternal- and paternal-allele methylation fractions (both in [0, 1]) is at least
`minDifference` (in (0, 1], default 0.4; inclusive). This is the allelic-DMR criterion of genome-wide imprinting
screens (|Δ| > 0.30 over ≥ 3 probes, Court et al. 2014, Genome Res 24:554; |Δ| > 0.20 with p < 0.001, Akbari et al.
2022, eLife 11:e77898); the default 0.4 is a library policy stricter than both. Each hit records:

- `parentalOrigin` — **Maternal** when the maternal allele is the more methylated one, otherwise **Paternal** (the
  methylated parental allele, not the expressed allele).
- `imprintingScore` — `|diff| / (maternal + paternal + 0.01)`, capped at 1 (a library relative-difference score, not published).
- `hasDMR` — `true` when `|diff| > 0.5` (library flag, not published).

For a statistical allele-specific test on read counts (Fisher exact + Benjamini–Hochberg, Akbari 2022 defaults) use the
C# API `EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts`. Sequence/epigenomic-feature classifiers (Luedi et
al. 2005/2007) are trained models whose parameters are not published and are not implemented.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#PredictImprintedGenes](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1371)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genes` | array | Yes | Per-gene `{ geneId, start, end, maternalMethylation, paternalMethylation }` |
| `minDifference` | number | No | Minimum allele methylation difference, in (0, 1] (default 0.4) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `imprinted[].geneId` | string | Gene identifier |
| `imprinted[].start` | integer | Gene start |
| `imprinted[].end` | integer | Gene end |
| `imprinted[].imprintingScore` | number | diff / (maternal + paternal + 0.01), capped at 1 |
| `imprinted[].parentalOrigin` | string | `Maternal` or `Paternal` |
| `imprinted[].hasDMR` | boolean | true when \|diff\| > 0.5 |

## Errors

| Code | Message |
|------|---------|
| 1001 | genes cannot be null |
| — | a methylation fraction outside [0, 1] / not finite, or `minDifference` not in (0, 1] (`ArgumentOutOfRangeException`) |

## Examples

### Example 1: Maternally methylated locus

IGF2 with maternal 0.9 / paternal 0.1 (diff 0.8):

**Response:**
```json
{ "imprinted": [ { "geneId": "IGF2", "start": 1000, "end": 2000, "imprintingScore": 0.7920792079207921, "parentalOrigin": "Maternal", "hasDMR": true } ] }
```

### Example 2: Below difference threshold

A balanced locus (0.5 / 0.5) is not imprinted:

**Response:**
```json
{ "imprinted": [] }
```

## Performance

- **Time Complexity:** O(n) for n genes
- **Space Complexity:** O(k) for k imprinted hits

## See Also

- [find_dmrs](find_dmrs.md) — differentially methylated regions between samples
- [methylation_profile](methylation_profile.md) — methylation summaries
