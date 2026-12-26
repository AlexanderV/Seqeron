# cluster_discordant_pairs

Cluster discordant read pairs into structural-variant candidates.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `cluster_discordant_pairs` |
| **Method ID** | `StructuralVariantAnalyzer.ClusterDiscordantPairs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Runs the BreakDancerMax algorithm on the supplied discordant pairs: anomalous reads are cut into regions
(window `clusterDistance`, regions of 7 bases or fewer are discarded), regions joined by at least `minSupport`
pairs give a call of the majority signature, and `quality` is the BreakDancer score (0-99). Concordant pairs
are ignored. The score background needs `coveredReferenceLength`; without it no score filter is applied by
default. Algorithm and deviations: [SV_Detection.md](../../../algorithms/StructuralVar/SV_Detection.md).

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.cs#L665](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs#L665)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `discordantPairs` | array | Yes | Discordant read-pair signatures |
| `clusterDistance` | integer | No | BreakDancer window d; omitted = derived, `max(mean - 2*readLength, 50)` lowered by the anomalous-read density |
| `minSupport` | integer | No | Minimum supporting pairs per cluster (BreakDancer `-r`, default 2) |
| `expectedInsertSize` / `insertSizeStdDev` | integer | No | Library statistics (400 / 50) |
| `cutoffSd` | number | No | Cutoff in standard deviations (3) |
| `minScore` | integer | No | Report scores above this; negative keeps all (-1) |
| `readLength` | integer | No | Read length, 0 if unknown |
| `coveredReferenceLength` | integer | No | Score background length |
| `matePairLibrary` | boolean | No | Outward-facing library (false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants[]` | object | SV candidates (id, chromosome, chromosome2, start/end, type, length, quality, supportingReads, sizeEstimate) |

## Errors

| Code | Message |
|------|---------|
| 1001 | discordantPairs cannot be null |

## Examples

### Example 1: Three interchromosomal pairs

Three chr1→chr2 pairs at nearby anchors form one Translocation with 3 supporting reads.

### Example 2: Below minimum support

A single anomalous pair is below the default `minSupport` of 2 (BreakDancer `-r`):

**Response:**
```json
{ "variants": [] }
```

## Performance

- **Time Complexity:** O(n log n) (sort + single clustering pass) for n pairs
- **Space Complexity:** O(n)

## See Also

- [find_discordant_pairs](find_discordant_pairs.md) — produce the discordant pairs
- [merge_overlapping_svs](merge_overlapping_svs.md) — merge SV calls
