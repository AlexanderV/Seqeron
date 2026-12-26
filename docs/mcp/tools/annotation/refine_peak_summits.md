# refine_peak_summits

Refine peak summits from strand-specific tag counts (MACS3 refinepeak).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `refine_peak_summits` |
| **Method ID** | `EpigeneticsAnalyzer.RefinePeakSummits` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 refinepeak` (`refinepeak_cmd.find_summit`, `FWTrack.compute_region_tags_from_peaks`): for each peak the + (Watson) and - (Crick) 5' ends in `[start - w, end + w]` are collected with MACS3's moving-index bookkeeping and the position maximising `2 sqrt(W_left C_right) - W_right - C_left` (first maximum) becomes the summit `[p, p+1)`; the name gets `_R` when the score exceeds the cutoff (held as float32) and `_F` otherwise. Checked against `macs3 refinepeak` on four simulated read/peak sets (windows 50/100, cutoffs 5/20, overlapping peaks).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BedGraphTools.cs#L333](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BedGraphTools.cs#L333)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Single-end reads (0-based half-open, with strand) |
| `peaks` | string | Yes | Peak rows: 'chrom start end name' per line |
| `windowSize` | integer | No (default 100) | Scan window on both sides (-w); default 100 |
| `cutoff` | number | No (default 5) | Score cutoff for _R (-c); default 5 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (array) | object | `chromosome`, `position` (0-based), `name` (`<peak>_R` / `<peak>_F`), `score` |

## Errors

| Code | Message |
|------|---------|
| 1001 | reads or peaks are empty |
| 1003 | A peak chromosome has no reads, a peak ends before it starts, or a malformed peak row |

## Examples

### Example: One peak with + reads upstream and - reads downstream

```json
{"tool": "refine_peak_summits", "arguments": {"reads": [{"chromosome": "chr1", "start": 480, "end": 516, "reverseStrand": false}, {"chromosome": "chr1", "start": 490, "end": 526, "reverseStrand": false}, {"chromosome": "chr1", "start": 490, "end": 526, "reverseStrand": false}, {"chromosome": "chr1", "start": 500, "end": 536, "reverseStrand": false}, {"chromosome": "chr1", "start": 505, "end": 541, "reverseStrand": false}, {"chromosome": "chr1", "start": 560, "end": 596, "reverseStrand": true}, {"chromosome": "chr1", "start": 570, "end": 606, "reverseStrand": true}, {"chromosome": "chr1", "start": 575, "end": 611, "reverseStrand": true}, {"chromosome": "chr1", "start": 580, "end": 616, "reverseStrand": true}, {"chromosome": "chr1", "start": 590, "end": 626, "reverseStrand": true}], "peaks": "chr1\t450\t650\tpeak1\n", "windowSize": 50, "cutoff": 1.0}}
```

**Response:**
```json
[{"chromosome": "chr1", "position": 547, "name": "peak1_R", "score": 2.8284271247461903}]
```
