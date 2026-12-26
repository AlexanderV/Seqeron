# cluster_split_reads

Cluster split reads into breakpoint candidates.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `cluster_split_reads` |
| **Method ID** | `StructuralVariantAnalyzer.ClusterSplitReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Calls `FindBreakpoints` with the same default window (5, ClipCrop): reads on the same chromosome, clipped on the same side
(`clipSide`), whose junctions (`supplementaryPosition`) are at most `clusterDistance` from their neighbour form
one breakpoint when there are at least `minSupport` of them. Position1 = Position2 = the rounded mean junction
(clipped reads alone do not locate the partner breakend; see `find_split_read_breakpoints`). `strand1` is `+`
for right clips, `-` for left clips. `quality` is the number of supporting reads.

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.SplitReads.cs#L183](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.SplitReads.cs#L183)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `splitReads` | array | Yes | Split reads to cluster |
| `clusterDistance` | integer | No | Max gap between adjacent junctions in a cluster (default 5) |
| `minSupport` | integer | No | Minimum supporting reads per cluster (default 2) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `breakpoints[]` | object | Breakpoints (positions, strands, supportingReads, quality) |

## Errors

| Code | Message |
|------|---------|
| 1001 | splitReads cannot be null |

## Examples

### Example 1: Two split reads at one junction

Both junctions are 2000, so the breakpoint is at 2000 with quality 2:

**Response:**
```json
{ "breakpoints": [ { "position1": 2000, "position2": 2000, "supportingReads": 2, "quality": 2 } ] }
```

### Example 2: Below minimum support

A single split read is below the default `minSupport` of 2:

**Response:**
```json
{ "breakpoints": [] }
```

## Performance

- **Time Complexity:** O(n log n) for n split reads
- **Space Complexity:** O(n)

## See Also

- [find_split_reads](find_split_reads.md) — produce the split reads
- [cluster_discordant_pairs](cluster_discordant_pairs.md) — read-pair clustering
