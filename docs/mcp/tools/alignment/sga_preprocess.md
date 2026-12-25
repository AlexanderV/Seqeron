# sga_preprocess

sga preprocess -p 0 (SGA 0.10.15): upper-cases reads, drops reads with an ambiguous base, then optionally hard clips, quality trims (-q, needs qualities), quality filters and dust filters them, runs the primer check (on by default) and drops reads shorter than minLength. Returns the surviving reads with their identifiers, in input order.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_preprocess` |
| **Method ID** | `SequenceAssembler.SgaPreprocess` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga preprocess -p 0 (SGA 0.10.15): upper-cases reads, drops reads with an ambiguous base, then optionally hard clips, quality trims (-q, needs qualities), quality filters and dust filters them, runs the primer check (on by default) and drops reads shorter than minLength. Returns the surviving reads with their identifiers, in input order.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaOverlap.cs#L76](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaOverlap.cs#L76)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Input sequence reads. |
| `qualities` | array | No | Phred+33 quality strings, one per read (needed by qualityTrim / qualityFilter); default none. |
| `readIds` | array | No | Read identifiers, one per read; default r0, r1, ... |
| `minLength` | integer | No | -m/--min-length (default 40). (default: 40) |
| `primerCheck` | boolean | No | Primer check (default true); false = --no-primer-check. (default: true) |
| `dustFilter` | boolean | No | --dust (default off). (default: false) |
| `dustThreshold` | number | No | --dust-threshold (default 4.0): a dust score at or above it drops the read. (default: 4.0) |
| `qualityTrim` | integer | No | -q/--quality-trim (default 0 = off). (default: 0) |
| `qualityFilter` | integer | No | -f/--quality-filter: drop a read with more bases of Phred <= 3 than this (default -1 = off). (default: -1) |
| `hardClip` | integer | No | -h/--hard-clip (default 0 = off). (default: 0) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `readIds` | array | identifiers of the surviving reads, input order |
| `reads` | array | their sequences (upper case, clipped / trimmed) |
| `qualities` | array | their quality strings (null without qualities) |
| `discarded` | integer | number of discarded reads |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- SGA `preprocess.cpp`, `PrimerScreen.cpp`, `Util.cpp` (dust); oracle `tools/review/oracles/B10/sga_preprocess_real_oracle.py`.
