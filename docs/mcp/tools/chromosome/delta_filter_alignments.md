# delta_filter_alignments

MUMmer delta-filter on nucmer alignment records: -i identity, -l length, -u uniqueness, -q/-r/-g LIS, -m many-to-many, -1 one-to-one, -o maximum overlap, -e epsilon.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `delta_filter_alignments` |
| **Method ID** | `GenomeAssemblyAnalyzer.DeltaFilter` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Order of operations as `delta-filter`: -i, -l, -u, -q, -r, -g, -m, -1; an alignment excluded by an earlier operation is ignored by later ones. LIS scores are (length - overlap)*identity^2, ties by alignment distance; with epsilon < 0 one of several equally good repeats is picked with the glibc `rand()` sequence of `srand(1)` (reproduced). Output order: with only -i/-l the input order, otherwise queries in ordinal id order. Port of mummer4/mummer `src/tigr/postnuc.cc`, `sw_align.cc`, `delta.cc`, `delta-filter.cc` (Marcais et al. 2018, PLoS Comput Biol 14:e1005944).

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.AnchorExtension.cs#L1493](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.AnchorExtension.cs#L1493)
- Algorithm doc: [Assembly_Comparison.md](../../algorithms/Assembly/Assembly_Comparison.md) section 6.4

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `alignments` | array | Yes | array |
| `minIdentity` | number | No | default 0 |
| `minLength` | integer | No | default 0 |
| `minUnique` | number | No | default 0 |
| `queryLis` | boolean | No | default False |
| `referenceLis` | boolean | No | default False |
| `globalLis` | boolean | No | default False |
| `manyToMany` | boolean | No | default False |
| `oneToOne` | boolean | No | default False |
| `maxOverlap` | number | No | default 100.0 |
| `epsilon` | number | No | default -1.0 |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ reference, query, referenceLength, queryLength, referenceStart, referenceEnd, queryStart, queryEnd, errors, similarityErrors, nonAlphas, delta[], isReverse, alignmentLength, identity, similarity }`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Alignments cannot be null |
| 4001 | Invalid argument: a coordinate below 1 or a negative sequence length (delta-filter cannot parse such a record); with minUnique > 0, an alignment ending past the declared sequence length (delta-filter -u segfaults) |
| 1002 | Minimum identity must be within [0, 100] |
| 1003 | Minimum length must be non-negative |
| 1004 | Minimum uniqueness must be within [0, 100] |
| 1005 | Maximum overlap must be within [0, 100] |

## References

- [GenomeAssemblyAnalyzer.DeltaFilter](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.AnchorExtension.cs#L1493)
- [find_syntenic_blocks_assemblies](find_syntenic_blocks_assemblies.md)
