# compare_bedgraphs

Compare two bedGraph tracks (MACS3 bdgcmp).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `compare_bedgraphs` |
| **Method ID** | `EpigeneticsAnalyzer.CompareBedGraphs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 bdgcmp` (`bdgcmp_cmd.py`, `bedGraphTrackI.make_ScoreTrackII_for_macs`, `ScoreTrackII.compute_*`) in single precision: treatment and control are cut at the union of their breakpoints up to the end of the shorter track and every segment is scored with `ppois` (-log10 P(X > int(t+p)) for Poisson(c+p)), `qpois` (Benjamini-Hochberg over the length-weighted p-scores, float32 rank as in `make_pq_table`), `subtract`, `logFE` log10((t+p)/(c+p)), `FE`, `logLR` (signed log10 likelihood ratio), `slogLR` (symmetric) and `max`. With `scalingFactor` != 1 both tracks are multiplied by it first (override of SPMR input). Checked row by row against `macs3 bdgcmp` on seven simulated track pairs and all eight methods (40 output files).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BedGraphTools.cs#L99](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BedGraphTools.cs#L99)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `treatment` | string | Yes | Treatment bedGraph text (chrom start end value; track/#/browse lines skipped) |
| `control` | string | Yes | Control bedGraph text |
| `method` | string | No (default "ppois") | Method: ppois, qpois, subtract, logFE, FE, logLR, slogLR, max |
| `pseudocount` | number | No (default 0) | Pseudocount added to both tracks (-p); default 0 |
| `scalingFactor` | number | No (default 1) | Scaling factor (-S); default 1 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (array) | object | `chromosome`, `start`, `end`, `value` (score, float32) |

## Errors

| Code | Message |
|------|---------|
| 1001 | treatment or control is empty |
| 1003 | Unknown method, malformed bedGraph row, no common chromosome, or a Poisson method with a control of 0 (MACS3: Lambda must > 0) |

## Examples

### Example: Fold enrichment with a pseudocount of 1

```json
{"tool": "compare_bedgraphs", "arguments": {"treatment": "chr1\t0\t10\t4\nchr1\t10\t30\t1\n", "control": "chr1\t0\t20\t1\nchr1\t20\t30\t3\n", "method": "FE", "pseudocount": 1.0}}
```

**Response:**
```json
[{"chromosome": "chr1", "start": 0, "end": 10, "value": 2.5}, {"chromosome": "chr1", "start": 10, "end": 20, "value": 1}, {"chromosome": "chr1", "start": 20, "end": 30, "value": 0.5}]
```
