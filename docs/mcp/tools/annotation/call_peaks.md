# call_peaks

Call ATAC-/ChIP-seq narrow peaks from aligned reads (MACS3 callpeak).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `call_peaks` |
| **Method ID** | `EpigeneticsAnalyzer.CallPeaks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Runs MACS3 3.1.0 `callpeak` (Zhang 2008) on aligned reads or fragments: duplicate filtering, the paired-peak fragment-size model
(or `noModel` extension), treatment pileup, local lambda (d, slocal, llocal and background), Poisson `-log10 p`, Benjamini-Hochberg
`-log10 q` and narrow peaks with summits, in single precision where MACS3 uses float32. Checked against `macs3 callpeak` on 21
parameter sets of simulated single-end and paired-end reads. `--broad`, `--call-summits`, `--down-sample` and file parsing are not
provided.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.PeakCalling.cs#L151](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PeakCalling.cs#L151)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `treatment` | array | Yes | Treatment reads (0-based half-open, with strand) or, with pairedEnd, fragments |
| `control` | array | No | Control (input) reads or fragments; omit for no control |
| `effectiveGenomeSize` | number | No (default 2913022398) | Effective genome size (-g); default 2913022398 (hs) |
| `pairedEnd` | boolean | No (default false) | The intervals are sequenced fragments (-f BEDPE); default false |
| `noModel` | boolean | No (default false) | Skip the fragment-size model and extend reads to extensionSize (--nomodel); default false |
| `extensionSize` | integer | No (default 200) | Fragment length for noModel / fixBimodal (--extsize); default 200 |
| `shift` | integer | No (default 0) | Shift of the 5' ends (--shift); default 0 |
| `fixBimodal` | boolean | No (default false) | Fall back to extensionSize when the model cannot be built (--fix-bimodal); default false |
| `modelFoldLower` | integer | No (default 5) | Lower fold-enrichment bound of model peaks (-m); default 5 |
| `modelFoldUpper` | integer | No (default 50) | Upper fold-enrichment bound of model peaks (-m); default 50 |
| `bandWidth` | integer | No (default 300) | Model band width (--bw); default 300 |
| `qValueCutoff` | number | No (default 0.05) | q-value cutoff (-q); default 0.05 |
| `pValueCutoff` | number | No | p-value cutoff (-p); when given, replaces the q-value cutoff |
| `keepDuplicates` | integer | No (default 1) | Duplicates kept per position and strand (--keep-dup N); default 1 |
| `keepAllDuplicates` | boolean | No (default false) | Keep all duplicates (--keep-dup all); default false |
| `autoKeepDuplicates` | boolean | No (default false) | Choose the duplicate limit by the binomial rule (--keep-dup auto); default false |
| `tagSize` | integer | No | Tag size (-s); default: mean length of the first 10 treatment reads |
| `minLength` | integer | No | Minimum peak length (--min-length); default the fragment size |
| `maxGap` | integer | No | Maximum gap merged inside a peak (--max-gap); default the tag size |
| `smallLocal` | integer | No (default 1000) | Small local lambda window (--slocal); default 1000, 0 = off |
| `largeLocal` | integer | No (default 10000) | Large local lambda window (--llocal); default 10000, 0 = off |
| `noLambda` | boolean | No (default false) | Use the background lambda only (--nolambda); default false |
| `scaleToLarge` | boolean | No (default false) | Scale the smaller dataset to the larger (--scale-to large); default false |
| `foldEnrichmentCutoff` | number | No (default 1.0) | Minimum fold enrichment (--fe-cutoff); default 1.0 |
| `includeTrack` | boolean | No (default false) | Also return the pileup, lambda, p and q score tracks; default false |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `peaks[]` | object | `chromosome`, `start`, `end`, `summit` (absolute), `pileup`, `foldEnrichment`, `pValueScore`, `qValueScore` |
| `fragmentSize` | number | d used to extend reads (mean fragment length for paired-end) |
| `tagSize`, `treatmentTotal`, `controlTotal` | integer | Tag size and tags after duplicate filtering |
| `alternativeFragmentSizes` | integer[] | Other candidate d of the model |
| `track` | object[] or null | With `includeTrack`: pileup, lambda, p and q score segments |

## Errors

| Code | Message |
|------|---------|
| 1001 | treatment (or control) is empty |
| 1003 | Invalid interval or option |
| 1005 | The fragment-size model cannot be built (fewer than 100 paired peaks); use noModel or fixBimodal |

## Examples

### Example 1: Three identical reads over background (no model, no control)

```json
{"tool": "call_peaks", "arguments": {"treatment": [{"chromosome": "chr1", "start": 1000, "end": 1036}, {"chromosome": "chr1", "start": 1000, "end": 1036}, {"chromosome": "chr1", "start": 1000, "end": 1036}], "effectiveGenomeSize": 3000, "noModel": true, "extensionSize": 100, "noLambda": true, "keepAllDuplicates": true}}
```

**Response:**
```json
{"peaks": [{"chromosome": "chr1", "start": 1000, "end": 1100, "summit": 1050, "pileup": 3, "foldEnrichment": 3.6363637447357178, "pValueScore": 5.414899826049805, "qValueScore": 2.373507022857666}], "fragmentSize": 100, "tagSize": 36, "treatmentTotal": 3, "controlTotal": 0, "alternativeFragmentSizes": [], "track": null}
```
