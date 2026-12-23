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

Flags candidate imprinted genes from allele-specific methylation (maternal- and paternal-allele fractions in [0, 1]) with a
**published allelic-DMR criterion** (`criterion`):

- **`Akbari2022Delta` (default)** — |maternal − paternal| > 0.20 (Akbari et al. 2022, eLife 11:e77898). Only the Δ leg of that
  criterion is evaluable from fractions; its p < 0.001 leg needs read counts (C# `PredictImprintedGenesFromAlleleCounts`:
  Fisher exact + Benjamini–Hochberg).
- `Court2014` — average |Δβ| > 0.3 over at least 3 informative probes (Court et al. 2014, Genome Res 24:554, Methods;
  PMC3975056). Requires `probeCount` for every gene; an optional `normalMethylation` applies the paper's further conditions
  (normal-tissue β between the two parental values and within 0.25–0.75). Its Limma P < 0.05 leg needs per-probe data and is not
  evaluated.
- `Legacy` — |Δ| >= `minDifference` (default 0.4; library policy, stricter than both published values) with the previous
  unsourced relative score and `hasDMR = |Δ| > 0.5`.

For the published criteria `imprintingScore` is |Δ| and `hasDMR` is `true` (the gene passed the criterion);
`parentalOrigin` is **Maternal** when the maternal allele is the more methylated one, otherwise **Paternal** (the methylated
parental allele, not the expressed allele). Sequence/epigenomic-feature classifiers (Luedi et al. 2005/2007) are trained
models whose parameters are not published and are not implemented.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L1370](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1370)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genes` | array | Yes | Per-gene `{ geneId, start, end, maternalMethylation, paternalMethylation, probeCount?, normalMethylation? }` (`probeCount` required for `Court2014`) |
| `minDifference` | number | No | Used only by `Legacy`: minimum allele methylation difference, in (0, 1] (default 0.4) |
| `criterion` | string | No | `Akbari2022Delta` (default), `Court2014` or `Legacy` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `imprinted[].geneId` | string | Gene identifier |
| `imprinted[].start` | integer | Gene start |
| `imprinted[].end` | integer | Gene end |
| `imprinted[].imprintingScore` | number | \|Δ\| (published criteria); `Legacy`: diff / (maternal + paternal + 0.01), capped at 1 |
| `imprinted[].parentalOrigin` | string | `Maternal` or `Paternal` |
| `imprinted[].hasDMR` | boolean | true when the gene passed the criterion (`Legacy`: \|diff\| > 0.5) |

## Errors

| Code | Message |
|------|---------|
| 1001 | genes cannot be null |
| — | a methylation fraction outside [0, 1] / not finite, or `minDifference` not in (0, 1] (`ArgumentOutOfRangeException`) |
| — | unknown `criterion`, or `Court2014` without `probeCount` (`ArgumentException`) |

## Examples

### Example 1: Maternally methylated locus

IGF2 with maternal 0.9 / paternal 0.1 (diff 0.8), default criterion:

**Response:**
```json
{ "imprinted": [ { "geneId": "IGF2", "start": 1000, "end": 2000, "imprintingScore": 0.8, "parentalOrigin": "Maternal", "hasDMR": true } ] }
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
