# sga_overlap_asqg

sga index + sga overlap -m minOverlap -e errorRate (SGA 0.10.15) on preprocessed reads: the ASQG text (HT header, one VT record per read with the substring tag SS, ED records in the order of the real hits file). With targetReads (-f/--target-file) the reads are searched in the index of the target reads: VT records for the reads only, every hit with differing ids (duplicates included), as sga does. Feed a self-overlap to assemble_sga_asqg or process_sga_asqg. Reads are upper-cased and must be A, C, G, T only (run sga_preprocess first).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_overlap_asqg` |
| **Method ID** | `SequenceAssembler.SgaOverlapAsqg` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga index + sga overlap -m minOverlap -e errorRate (SGA 0.10.15) on preprocessed reads: the ASQG text (HT header, one VT record per read with the substring tag SS, ED records in the order of the real hits file). With targetReads (-f/--target-file) the reads are searched in the index of the target reads: VT records for the reads only, every hit with differing ids (duplicates included), as sga does. Feed a self-overlap to assemble_sga_asqg or process_sga_asqg. Reads are upper-cased and must be A, C, G, T only (run sga_preprocess first).

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaOverlap.cs#L333](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaOverlap.cs#L333)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Preprocessed reads (A, C, G, T). |
| `readIds` | array | No | Read identifiers, unique, without white space; default r0, r1, ... |
| `minOverlap` | integer | No | -m/--min-overlap (default 45). (default: 45) |
| `errorRate` | number | No | -e/--error-rate (default 0 = exact overlaps). (default: 0.0) |
| `exhaustive` | boolean | No | --exhaustive: also write transitive overlaps (default false = irreducible only). (default: false) |
| `inputName` | string | No | Input file name written in the header tag IN:Z (default reads.pp.fa). (default: reads.pp.fa) |
| `seedLength` | integer | No | -l/--seed-length (0 = computed by SGA's rule). (default: 0) |
| `seedStride` | integer | No | -s/--seed-stride (0 = computed). (default: 0) |
| `targetReads` | array | No | -f/--target-file: reads to search the queries against (A, C, G, T); omitted = the reads themselves. |
| `targetIds` | array | No | Identifiers of targetReads, unique; default t0, t1, ... |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `asqg` | string | the ASQG text of sga overlap |
| `readCount` | integer | number of VT records |
| `edgeCount` | integer | number of ED records |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- SGA `overlap.cpp`, `OverlapAlgorithm.cpp`; oracle `tools/review/oracles/B10/sga_pipeline_real_oracle.py` (ASQG record-for-record with apt sga 0.10.15); `-f`: `OverlapCommon.cpp` `parseHitsString`, oracle `sga_overlap_target_file_real_oracle.py`.
