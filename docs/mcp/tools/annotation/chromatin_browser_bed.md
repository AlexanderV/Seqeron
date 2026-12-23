# chromatin_browser_bed

UCSC browser BED from a segmentation (ChromHMM `MakeBrowserFiles`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `chromatin_browser_bed` |
| **Method ID** | `EpigeneticsAnalyzer.ToBrowserDenseBed` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Dense (BED9) or expanded (BED12, one row per state and chromosome) with `itemRgb`; byte-identical to the jar with its default colours. `roadmap15`/`roadmap18` palettes are the Roadmap colormap files.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.ChromHmm.Analysis.cs#L453](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.Analysis.cs#L453)
- Algorithm: [Chromatin_State_Prediction.md](../../../algorithms/Epigenetics/Chromatin_State_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | array | Yes | Segmentation rows `{chromosome, start, end, state}`; `state` is the 1-based ChromHMM state number (E1 = 1) |
| `trackName` | string | Yes | Track name |
| `view` | string | No | `dense` (default) or `expanded` |
| `palette` | string | No | `default`, `roadmap15`, `roadmap18` |
| `stateColors` | string[] | No | "r,g,b" per state |
| `stateLabels` | string[] | No | Label per state |
| `includeHeader` | boolean | No | Track header lines (true) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `bed` | string | BED text |

## Errors

- Invalid segments, unknown view/palette or a state without a colour (`ArgumentException`)

## Examples

### Example 1

**Request:**
```json
{"segments": [{"chromosome": "chr1", "start": 0, "end": 200, "state": 2}], "trackName": "s", "palette": "roadmap15", "includeHeader": false}
```

**Response:**
```json
{"bed": "chr1\t0\t200\t2\t0\t.\t0\t200\t255,69,0\n"}
```

## Performance

- **Time Complexity:** O(input size x states)
