# bisulfite_mbias

M-bias table of aligned bisulfite reads.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bisulfite_mbias` |
| **Method ID** | `EpigeneticsAnalyzer.ComputeMBias` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Builds the M-bias table of the Bismark v0.24.2 methylation extractor (`M-bias.txt`): for each read number, context and read position
(1-based, in sequencing orientation, after trimming) the number of methylated and unmethylated calls. Methylation that varies with
read position indicates end-repair or conversion artefacts (Hansen 2012); trim them with the `ignore*` options of
[methylation_from_bisulfite](methylation_from_bisulfite.md). The library is checked against the extractor on 240 generated cases
(8251 calls).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BisulfiteExtraction.cs#L135](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BisulfiteExtraction.cs#L135)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `referenceSequence` | string | Yes | Reference DNA sequence |
| `bisulfiteReads` | array | No | Single-end bisulfite reads; not together with readPairs |
| `readPairs` | array | No | Paired-end reads; not together with bisulfiteReads |
| `ignoreFivePrime` | integer | No (default 0) | Bases ignored at the 5' end of every read (read 1 of a pair); default 0 |
| `ignoreThreePrime` | integer | No (default 0) | Bases ignored at the 3' end (read 1); default 0 |
| `ignoreFivePrimeRead2` | integer | No (default 0) | Paired-end: bases ignored at the 5' end of read 2; default 0 |
| `ignoreThreePrimeRead2` | integer | No (default 0) | Paired-end: bases ignored at the 3' end of read 2; default 0 |
| `includeOverlap` | boolean | No (default false) | Paired-end: count the overlap of the two mates twice (--include_overlap); default false |
| `minBaseQuality` | integer | No (default 0) | Skip calls of bases with Phred quality below this value (needs qualities); default 0 = off |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `positions[]` | object | `readNumber`, `context`, `position`, `methylated`, `unmethylated`, `methylationLevel` (null without calls) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Reference sequence cannot be null or empty |
| 1001 | Give either bisulfiteReads or readPairs (non-empty) |
| 1003 | Invalid trimming, quality or read-pair input |

## Examples

### Example 1: One read with a methylated and an unmethylated CpG

```json
{"tool": "bisulfite_mbias", "arguments": {"referenceSequence": "ACGTACGTAC", "bisulfiteReads": [{"readSequence": "ACGTATGTAC", "startPosition": 0}]}}
```

**Response:**
```json
{"positions": [{"readNumber": 1, "context": "CpG", "position": 1, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CpG", "position": 2, "methylated": 1, "unmethylated": 0, "methylationLevel": 1}, {"readNumber": 1, "context": "CpG", "position": 3, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CpG", "position": 4, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CpG", "position": 5, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CpG", "position": 6, "methylated": 0, "unmethylated": 1, "methylationLevel": 0}, {"readNumber": 1, "context": "CHG", "position": 1, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHG", "position": 2, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHG", "position": 3, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHG", "position": 4, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHG", "position": 5, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHG", "position": 6, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHH", "position": 1, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHH", "position": 2, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHH", "position": 3, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHH", "position": 4, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHH", "position": 5, "methylated": 0, "unmethylated": 0, "methylationLevel": null}, {"readNumber": 1, "context": "CHH", "position": 6, "methylated": 0, "unmethylated": 0, "methylationLevel": null}]}
```
