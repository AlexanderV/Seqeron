# predict_fragment_size

Predict the fragment size of a library (MACS3 predictd).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `predict_fragment_size` |
| **Method ID** | `EpigeneticsAnalyzer.PredictFragmentSize` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 predictd` (`predictd_cmd.py`, `PeakModel`): single-end reads go through the paired-peak cross-correlation model of `callpeak` without duplicate filtering (needs at least 100 paired plus/minus-strand peaks; MACS3: "Can't find enough pairs of symmetric peaks to build model"); the result is the fragment size d and the other candidate maxima. Paired-end input returns the mean fragment length (MACS3 ignores `-g`, `-s`, `--bw`, `--d-min`, `-m` there). Checked against `macs3 predictd` 3.1.0 on 10 simulated libraries (d = 144 .. 148, the not-enough-pairs failure, `--d-min`, paired-end).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MacsCommands.cs#L221](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MacsCommands.cs#L221)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads or, with pairedEnd, fragments |
| `pairedEnd` | boolean | No (default false) | The intervals are sequenced fragments (-f BEDPE); default false |
| `effectiveGenomeSize` | number | No (default 2913022398) | Effective genome size (-g); default 2913022398 (hs) |
| `bandWidth` | integer | No (default 300) | Model band width (--bw); default 300 |
| `minFragmentSize` | integer | No (default 20) | Minimum fragment size candidate (--d-min); default 20 |
| `modelFoldLower` | integer | No (default 5) | Lower fold-enrichment bound of model peaks (-m); default 5 |
| `modelFoldUpper` | integer | No (default 50) | Upper fold-enrichment bound of model peaks (-m); default 50 |
| `tagSize` | integer/null | No (default null) | Tag size (-s); default the mean length of the first 10 reads |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (object) | object | `fragmentSize`, `alternativeFragmentSizes`, `tagSize`, `totalTags`, `pairedPeaks` |

## Errors

| Code | Message |
|------|---------|
| 1001 | reads is empty |
| 1003 | Invalid option (band width, fold bounds, tag size) |
| 1004 | Fewer than 100 paired peaks, or no maximum above minFragmentSize |

## Examples

### Example: Paired-end: two fragments of 200 and 300 bp

```json
{"tool": "predict_fragment_size", "arguments": {"reads": [{"chromosome": "chr1", "start": 0, "end": 200, "reverseStrand": false}, {"chromosome": "chr1", "start": 50, "end": 350, "reverseStrand": false}], "pairedEnd": true}}
```

**Response:**
```json
{"fragmentSize": 250, "alternativeFragmentSizes": [], "tagSize": 250, "totalTags": 2, "pairedPeaks": 0}
```
