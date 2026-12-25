# velveth_no_hash

velveth -noHash (Velvet 1.2.10): reads the read files and writes the Sequences file (or, with createBinary, CnyUnifiedSeq and CnyUnifiedSeq.names) without hashing the reads, so no Roadmaps file and no k is involved.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `velveth_no_hash` |
| **Method ID** | `VelvetReadFiles.Read` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

velveth -noHash (Velvet 1.2.10): reads the read files and writes the Sequences file (or, with createBinary, CnyUnifiedSeq and CnyUnifiedSeq.names) without hashing the reads, so no Roadmaps file and no k is involved.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/VelvetReadFiles.cs#L95](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/VelvetReadFiles.cs#L95)
- Algorithm: [De Bruijn Graph Assembly](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `readFiles` | array | Yes | Read files in command-line order: {contentBase64, format (fasta \| fastq \| raw \| raw.gz \| auto), category (0 -short, 1 -shortPaired, 2 -short2, 3 -shortPaired2, 4 -long, 5 -longPaired, 6 -reference), mateBase64 (right file of -separate)}. |
| `createBinary` | boolean | No | velveth -create_binary (default false). (default: false) |
| `strandSpecific` | boolean | No | velveth -strand_specific (stored in the CnyUnifiedSeq header; default false). (default: false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `readCount` | integer | reads collected |
| `sequences` | string | the `Sequences` file (null with createBinary) |
| `binary` | object | `CnyUnifiedSeq` (base64) and `.names` (null without createBinary) |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- Velvet `run.c` (`-noHash`), `readSet.c`; oracle `tools/review/oracles/B10/velvet_nohash_real_oracle.py`.
