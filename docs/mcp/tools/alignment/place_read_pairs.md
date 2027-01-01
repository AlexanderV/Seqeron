# place_read_pairs

Places both mates of every read pair on the contigs with the Bowtie 2 placement model of align_read and (both mates of pair i are seeded with the name i, as bowtie2 names unnamed pairs) returns the pairs whose two mates are placed, as placements (contig index, 0-based leftmost start, aligned reference length, reverse strand, mate bases on the contig's forward strand) ready for build_scaffold_links. As SSPACE-Basic's `bowtie -m 1`, with uniqueOnly (default) a mate is placed only when exactly one contig carries a valid alignment and that alignment has no second-best alignment; uniqueOnly = false takes the best-scoring alignment (ties: lower contig). Unplaced pairs are dropped (the input index is not preserved). Mapper deviation: the Bowtie 2 model (heuristic search by default since R21b), not Bowtie 1 -v.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `place_read_pairs` |
| **Method ID** | `SequenceAssembler.PlaceReadPairs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Places both mates of every read pair on the contigs with the Bowtie 2 placement model of align_read and (both mates of pair i are seeded with the name i, as bowtie2 names unnamed pairs) returns the pairs whose two mates are placed, as placements (contig index, 0-based leftmost start, aligned reference length, reverse strand, mate bases on the contig's forward strand) ready for build_scaffold_links. As SSPACE-Basic's `bowtie -m 1`, with uniqueOnly (default) a mate is placed only when exactly one contig carries a valid alignment and that alignment has no second-best alignment; uniqueOnly = false takes the best-scoring alignment (ties: lower contig). Unplaced pairs are dropped (the input index is not preserved). Mapper deviation: the Bowtie 2 model (heuristic search by default since R21b), not Bowtie 1 -v.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.ReadPairs.cs#L30](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.ReadPairs.cs#L30)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | array | Yes | Contig sequences (non-empty). |
| `pairs` | array | Yes | Read pairs {read1, read2} in the library's sequenced orientation. |
| `uniqueOnly` | boolean | No | Bowtie -m 1: use only uniquely placed mates (default true). (default: true) |
| `placementMode` | string | No | Placement model: 'end-to-end' (default, Bowtie 2 heuristic search) or 'local'; 'exhaustive' / 'exhaustive-local' = the exhaustive model that was the default before R21b. (default: "end-to-end") |
| `readGapOpen` | integer | No | --rdg constant (default 5). (default: 5) |
| `readGapExtend` | integer | No | --rdg linear term (default 3). (default: 3) |
| `refGapOpen` | integer | No | --rfg constant (default 5). (default: 5) |
| `refGapExtend` | integer | No | --rfg linear term (default 3). (default: 3) |
| `maxMismatchPenalty` | integer | No | --mp maximum mismatch penalty (default 6). (default: 6) |
| `minMismatchPenalty` | integer | No | --mp minimum mismatch penalty (default 2). (default: 2) |
| `nPenalty` | integer | No | --np (default 1). (default: 1) |
| `gapBarrier` | integer | No | --gbar (default 4, >= 1). (default: 4) |
| `matchBonus` | integer | No | --ma match bonus (local only). Omit for the mode default. (default: null) |
| `scoreMin` | string | No | --score-min function 'T[,constant[,coefficient]]' (omitted parts keep the mode default); omit for the mode default. (default: null) |
| `nCeilFraction` | number | No | --n-ceil fraction of the read length (default 0.15). (default: null) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `placements` | array | see the tool description |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- SSPACE-Basic v2.0 mapping step (`bowtie -m 1`); oracle `tools/review/oracles/B10/readpairs_oracle.py`.
