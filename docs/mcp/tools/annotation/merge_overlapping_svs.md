# merge_overlapping_svs

Merge overlapping structural variants of the same type.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `merge_overlapping_svs` |
| **Method ID** | `StructuralVariantAnalyzer.MergeOverlappingSVs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Merges calls of the same type and chromosome(s) whose reciprocal overlap (overlap / length, for both calls, on
closed intervals; bedtools `-f -r`) with the group's first call is at least `overlapFraction`. Translocations
merge when both breakends are within `maxBreakendDistance` (SURVIVOR). Other calls lying between two
mergeable ones do not prevent merging. A translocation listed as chrB/chrA is the same adjacency as chrA/chrB.
The merged call keeps the first id, spans the union, sums supporting reads and takes the maximum quality. Its
`length` keeps the meaning it has in the median-start member (as SURVIVOR `merge` takes `SVLEN` from that
record): a coordinate-derived length is recomputed over the union; a size estimate or inserted length is that
member's.

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.cs#L1523](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs#L1523)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | Structural variants to merge |
| `overlapFraction` | number | No | Minimum reciprocal overlap fraction in (0, 1] (default 0.5; bedtools `-f` range) |
| `maxBreakendDistance` | integer | No | Breakend distance for translocations (default 1000) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `merged` | array | Merged structural variants |

## Errors

| Code | Message |
|------|---------|
| 1001 | variants cannot be null |
| 1002 | overlapFraction not in (0, 1] or negative maxBreakendDistance |

## Examples

### Example 1: Two overlapping deletions merge

del1 (1000–2000) and del2 (1500–2500) overlap reciprocally by just over 0.5 and merge into 1000–2500 with
summed support (8) and max quality (40).

### Example 2: Different types not merged

A Deletion and a Duplication at the same span are kept separate:

**Response:**
```json
{ "merged": [ { "type": "Deletion" }, { "type": "Duplication" } ] }
```

## Performance

- **Time Complexity:** O(n log n) for n SVs
- **Space Complexity:** O(n)

## See Also

- [cluster_discordant_pairs](cluster_discordant_pairs.md) / [identify_cnvs](identify_cnvs.md) — SV sources
- [filter_svs](filter_svs.md) — filter SV calls
