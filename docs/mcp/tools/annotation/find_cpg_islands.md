# find_cpg_islands

Identify CpG islands using the Gardiner-Garden & Frommer criteria.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_cpg_islands` |
| **Method ID** | `EpigeneticsAnalyzer.FindCpGIslands` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Implements the Takai & Jones (2002, PNAS 99:3740, Fig. 1) island search with the Gardiner-Garden & Frommer
(1987) criteria (GC fraction ≥ `minGc` **and** CpG O/E ≥ `minCpGRatio`): a 200-bp window is shifted 1 bp until
it qualifies, then window-length jumps extend it while windows qualify, the failed window is shifted back 1 bp
toward the 5′ end until it qualifies, the whole island is trimmed 1 bp per side until it meets the criteria,
islands closer than `joinGap` (100) bp are joined and re-trimmed (kept apart if the union cannot qualify), and
the `minLength` filter is applied last. Each island reports its 0-based inclusive start, exclusive end, GC
fraction (A/C/G/T/U denominator) and CpG O/E ratio (`CpG·N/(C·G)`, N = island length). The stricter Takai &
Jones set is `minLength 500, minGc 0.55, minCpGRatio 0.65`; the paper's "at least seven CpGs in these 200 bp"
condition is `minWindowCpGCount 7` (off by default).

Defaults follow the standard definition: `minLength = 200`, `minGc = 0.5`, `minCpGRatio = 0.6`.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L504](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L504)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Nucleotide sequence (min length: 1) |
| `minLength` | integer | No | Minimum island length in nt (default 200) |
| `minGc` | number | No | Minimum GC fraction 0..1 (default 0.5) |
| `minCpGRatio` | number | No | Minimum CpG O/E ratio (default 0.6) |
| `joinGap` | integer | No | Join islands separated by fewer than this many bp (default 100; 0 disables) |
| `windowLength` | integer | No | Search window in bp (default: `min(minLength, 200)`, the Takai & Jones window) |
| `minWindowCpGCount` | integer | No | Minimum CpG count in every qualifying window (default 0 = off; Takai & Jones: 7) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `islands[].start` | integer | 0-based inclusive start |
| `islands[].end` | integer | Exclusive end |
| `islands[].gcContent` | number | GC fraction over the island (0..1) |
| `islands[].cpGRatio` | number | CpG observed/expected ratio over the island |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Examples

### Example 1: Perfect CpG island

**User Prompt:**
> Find CpG islands in a 200 bp run of CG repeats.

**Response:**
```json
{ "islands": [ { "start": 0, "end": 200, "gcContent": 1.0, "cpGRatio": 2.0 } ] }
```

Every window is 100% GC with CpG O/E = 2.0, forming one island spanning 0–200.

### Example 2: Below minimum length

A 100 bp sequence is shorter than the default 200 bp minimum:

**Response:**
```json
{ "islands": [] }
```

## Performance

- **Time Complexity:** O(n) window evaluations in O(1) each (prefix sums); trimming is O(island length)
- **Space Complexity:** O(n)

## See Also

- [cpg_observed_expected](cpg_observed_expected.md) — CpG O/E ratio for a single sequence
- [find_cpg_sites](find_cpg_sites.md) — CpG dinucleotide positions
