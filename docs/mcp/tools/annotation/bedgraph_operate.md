# bedgraph_operate

Operate on a bedGraph track (MACS3 bdgopt).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `bedgraph_operate` |
| **Method ID** | `EpigeneticsAnalyzer.OperateBedGraph` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 bdgopt` (`bdgopt_cmd.py`, `bedGraphTrackI.apply_func`, `p2q`): `multiply`, `add`, `max`, `min` (value with the parameter) and `p2q` (-log10 p-values to -log10 Benjamini-Hochberg q-values over the length-weighted scores of the whole track). The track is read with MACS3's baseline rule (a first row after 0 is preceded by a 0 segment; gaps are absorbed); arithmetic is double, results float32; the rows of multiply/add/max/min are not merged, those of p2q are. `p2q` implements the documented rank q = p + log10(rank) - log10(N) of MACS2 2.2.9.1 and MACS3 3.0.0-3.0.2; MACS3 3.1.0 has the rank update (`# k += l`) commented out in `BedGraph.p2q`, so it returns p - log10(N) with the rank fixed at 1 (also in the 3.0.3 and master `.py` sources). That regression is not reproduced; the oracle of the `p2q` cases is MACS3 3.0.2. The other methods are checked against `macs3 bdgopt` 3.1.0 on 27 runs.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MacsCommands.cs#L385](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MacsCommands.cs#L385)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `bedGraph` | string | Yes | bedGraph text (chrom start end value; track/#/browse lines skipped) |
| `method` | string | Yes | Method: multiply, add, max, min or p2q |
| `parameter` | number | No (default 0) | The parameter of multiply/add/max/min (-p); ignored by p2q; default 0 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (array) | object | of `chromosome`, `start`, `end`, `value` (float32) |

## Errors

| Code | Message |
|------|---------|
| 1001 | bedGraph is empty |
| 1003 | Unknown method, or a malformed bedGraph row |

## Examples

### Example: p2q on two segments (p = 2 over 10 bp, p = 1 over 10 bp)

```json
{"tool": "bedgraph_operate", "arguments": {"bedGraph": "chr1\t0\t10\t2\nchr1\t10\t20\t1\n", "method": "p2q"}}
```

**Response:**
```json
[{"chromosome": "chr1", "start": 0, "end": 20, "value": 0.6989699602127075}]
```
