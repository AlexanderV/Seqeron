# pileup_reads

Pile up reads into a bedGraph track (MACS3 pileup).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `pileup_reads` |
| **Method ID** | `EpigeneticsAnalyzer.PileupReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Ports `macs3 pileup` (`pileup_cmd.py`, `PileupV2.pileup_from_*`): single-end reads are extended from their 5' ends by `extensionSize` (+ strand to the right, - strand to the left; with `bothDirections` (`-B`) the extension is 2 x `extensionSize`, split evenly around the 5' end); paired-end fragments are piled up as they are. Rows run from the previous breakpoint, merge equal neighbouring values and, as MACS3, list the chromosomes in order of first appearance (single-end) or sorted (paired-end). Checked against `macs3 pileup` 3.1.0 on 8 libraries.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.MacsCommands.cs#L258](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.MacsCommands.cs#L258)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads or, with pairedEnd, fragments |
| `pairedEnd` | boolean | No (default false) | The intervals are sequenced fragments (-f BEDPE); default false |
| `extensionSize` | integer | No (default 200) | Extension size (--extsize); default 200 |
| `bothDirections` | boolean | No (default false) | Extend to both sides of the 5' end (-B/--both-direction); default false |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (array) | object | of `chromosome`, `start`, `end`, `value` |

## Errors

| Code | Message |
|------|---------|
| 1001 | reads is empty |
| 1003 | A read with end <= start, or a non-positive extension size |

## Examples

### Example: One + read at 100, extended 50 bp

```json
{"tool": "pileup_reads", "arguments": {"reads": [{"chromosome": "chr1", "start": 100, "end": 136, "reverseStrand": false}], "extensionSize": 50}}
```

**Response:**
```json
[{"chromosome": "chr1", "start": 0, "end": 100, "value": 0}, {"chromosome": "chr1", "start": 100, "end": 150, "value": 1}]
```
