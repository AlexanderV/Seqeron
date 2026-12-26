# combine_bedgraph_replicates

Combine replicate bedGraph tracks (MACS3 cmbreps).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `combine_bedgraph_replicates` |
| **Method ID** | `EpigeneticsAnalyzer.CombineBedGraphReplicates` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 cmbreps` (`cmbreps_cmd.py`, `bedGraphTrackI.overlie`): the replicate tracks are cut at the union of their breakpoints over the chromosomes they all contain (up to the end of the shortest track) and combined with `fisher` (Fisher's combined probability test of -log10 p-value tracks: -log10 of the chi-square upper tail with 2n degrees of freedom at 2 sum / log10(e), `chisq_logp_e`), `max` or `mean`; neighbouring rows of equal combined value merge. Checked against `macs3 cmbreps` 3.1.0 on 11 replicate sets (2-4 replicates, shifted chromosomes).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MacsCommands.cs#L507](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MacsCommands.cs#L507)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `replicates` | array | Yes | bedGraph text of each replicate (at least two) |
| `method` | string | No (default "fisher") | Method: fisher, max or mean; default fisher |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (array) | object | of `chromosome`, `start`, `end`, `value` (float32) |

## Errors

| Code | Message |
|------|---------|
| 1001 | replicates is empty |
| 1003 | Fewer than two replicates, unknown method, malformed bedGraph row or no chromosome common to all replicates |

## Examples

### Example: Max of two replicates

```json
{"tool": "combine_bedgraph_replicates", "arguments": {"replicates": ["chr1\t0\t10\t1\nchr1\t10\t20\t3\n", "chr1\t0\t20\t2\n"], "method": "max"}}
```

**Response:**
```json
[{"chromosome": "chr1", "start": 0, "end": 10, "value": 2}, {"chromosome": "chr1", "start": 10, "end": 20, "value": 3}]
```
