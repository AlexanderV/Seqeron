# find_accessible_regions

Identify accessible chromatin regions (ATAC-seq-like peaks) from per-position signal.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_accessible_regions` |
| **Method ID** | `EpigeneticsAnalyzer.FindAccessibleRegions` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

MACS3 `bdgpeakcall` narrow-peak calling (Zhang et al. 2008, Genome Biol 9:R137) over a per-position score track,
verified bin-for-bin against `macs3 bdgpeakcall` 3.1.0. Each sample covers `[position, position + binWidth)`
(default 1 bp). A bin is accessible when `signal >= threshold`; accessible bins are merged while the gap between them
(next start − previous end, bp) is **≤ `maxGap`**; a merged peak is reported only when its length (last end − first
start) is **≥ `minWidth`** bp. Unsampled positions count as below the threshold. Each region carries its maximum
signal (`accessibilityScore`), the MACS `summitPosition` (the middle one of the equal-valued runs tied for the maximum;
a run's position is its midpoint) and `peakType`, the constant `narrowPeak` (the output class of MACS `bdgpeakcall`; the
former unsourced Strong/Moderate/Weak score tiers were removed). `end` is the last covered base (inclusive; the MACS bed end
is `end + 1`). `nearbyGenes` lists the ids of the optional `genes` intervals that overlap the peak (peak `[start, end]` against
feature `[start, end)`, the same rule as DMR annotation: `peak.start < feature.end && feature.start <= peak.end`); it is empty
when no `genes` are supplied.

Defaults: `threshold = 5`, `minWidth = 200`, `maxGap = 30`, `binWidth = 1` - the defaults of `macs3 bdgpeakcall` (`-c 5`, `-l 200`, `-g 30`; MACS 3.1.0 `--help`, verified bin-for-bin against a run with no options). The former 0.5 / 100 / 50 had no source (audit R3-A7.1).

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L1275](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1275)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `accessibilitySignal` | array | Yes | Per-position `{ position, signal }` |
| `threshold` | number | No | Signal cutoff for an accessible bin, inclusive (default 5 = `bdgpeakcall -c`) |
| `minWidth` | integer | No | Minimum region width in bp (default 200 = `-l`) |
| `maxGap` | integer | No | Maximum gap in bp between accessible bins merged into one region (default 30 = `-g`) |
| `binWidth` | integer | No | Width in bp of every sample's bin (default 1) |
| `genes` | array | No | Optional gene/feature intervals `{ id, start, end }` (half-open) in the signal's coordinates, used to populate `nearbyGenes` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `regions[].start` | integer | Region start |
| `regions[].end` | integer | Last covered base (inclusive) |
| `regions[].summitPosition` | integer | MACS summit position |
| `regions[].accessibilityScore` | number | Maximum signal in the region |
| `regions[].peakType` | string | Always `narrowPeak` (MACS output class) |
| `regions[].nearbyGenes` | string[] | Ids of the supplied `genes` intervals overlapping the region (empty without `genes`) |

## Errors

| Code | Message |
|------|---------|
| 1001 | accessibilitySignal cannot be null |
| — | NaN signal, NaN or infinite threshold, duplicate positions, negative `minWidth`/`maxGap`, `binWidth` < 1 (`ArgumentException`/`ArgumentOutOfRangeException`) |

## Examples

### Example 1: Single strong peak

Positions 0, 10, …, 200 at signal 9 (1-bp bins, 9-bp gaps ≤ maxGap 30) form one region of length 201 ≥ `minWidth` 200; the 21 non-adjacent 1-bp bins tie for the maximum, and the MACS summit is the middle one (the 11th, position 100):

**Response:**
```json
{ "regions": [ { "start": 0, "end": 200, "accessibilityScore": 9, "peakType": "narrowPeak", "nearbyGenes": [], "summitPosition": 100 } ] }
```

### Example 2: All below threshold

```json
{ "regions": [] }
```

## Performance

- **Time Complexity:** O(n log n) (sort by position) for n signal points
- **Space Complexity:** O(n)

## See Also

- [predict_chromatin_state](predict_chromatin_state.md) — chromatin state from histone marks
- [annotate_histone_modifications](annotate_histone_modifications.md) — per-interval chromatin state
