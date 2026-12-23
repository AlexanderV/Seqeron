# find_protein_low_complexity_regions

Low-complexity regions in a protein via the SEG algorithm.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_protein_low_complexity_regions` |
| **Method ID** | `ProteinMotifFinder.FindLowComplexityRegions` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds **low-complexity regions** in a protein with the two-stage SEG algorithm (Wootton &
Federhen 1993, 1996). The regions are the ones NCBI `segmasker` masks.

1. A window whose Shannon entropy (bits/residue) is at most `K1` triggers. It is extended over
   the neighbouring windows with entropy at most `K2`.
2. Each raw segment is reduced to its subsequence of lowest probability P0 (fewer than 50
   residues are trimmed). Overlapping segments are merged.

Each region reports its 0-based inclusive start and end, and the entropy of its whole
composition (the `complexity=` value of `seg -l`). Only the 20 standard residues are counted; a
window with more than two other symbols is not evaluated.

To get the regions of the stand-alone `seg` program instead, pass `compatibility: "seg"`,
`maxTrim: 100` and `maxNonStandardResidues: -1`.

## Core Documentation Reference

- Source: [ProteinMotifFinder.cs#L1444](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs#L1444)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `windowSize` | integer | No | Sliding window size W (default 12, ≥ 1) |
| `triggerComplexity` | number | No | Trigger complexity K1 in bits/residue (default 2.2) |
| `extensionComplexity` | number | No | Extension complexity K2 in bits/residue (default 2.5) |
| `maxTrim` | integer | No | Trim limit in residues (`seg -t`): 50 as BLAST+ (default), 100 as the stand-alone `seg` |
| `maxNonStandardResidues` | integer | No | Most non-standard symbols (X, B, Z, U, *, ...) in an evaluated window: 2 as BLAST+ (default), -1 = no limit as the stand-alone `seg` |
| `minHighComplexityLength` | integer | No | Minimum length of a high-complexity segment (`seg -m`, default 0); shorter ones are merged into the adjacent regions. Ignored when mergeOverlaps is false |
| `mergeOverlaps` | boolean | No | False: report overlapping segments one by one (`seg -o`). Default true |
| `compatibility` | string | No | Program to reproduce exactly where SEG implementations disagree: none (default, keeps every segment), segmasker (BLAST+, loses some left-trim segments) or seg (stand-alone program; its defaults also need maxTrim 100 and maxNonStandardResidues -1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | Low-complexity regions: `{ start, end, complexity }` (0-based inclusive; bits/residue) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Window size must be at least 1 |
| 1003 | Trim limit must be at least 0 |
| 1004 | Limit on non-standard residues must be at least -1 |
| 1005 | Minimum high-complexity length must be at least 0 |
| 1006 | Compatibility must be 'none', 'segmasker' or 'seg' |

## Examples

### Example 1: Poly-Q low-complexity region

**User Prompt:**
> Find low-complexity regions in a protein with a flanked poly-Q tract.

**Expected Tool Call:**
```json
{
  "tool": "find_protein_low_complexity_regions",
  "arguments": { "proteinSequence": "ACDEFGHIKLMN + Q×20 + NMLKIHGFEDCA" }
}
```

**Response:**
```json
{ "items": [ { "start": 12, "end": 31, "complexity": 0.0 } ] }
```
The raw segment (residues 6–37) is trimmed to the poly-Q tract.

### Example 2: All distinct residues (high complexity)

**User Prompt:**
> Low-complexity regions in "ACDEFGHIKLMNPQRSTVWY"?

**Expected Tool Call:**
```json
{
  "tool": "find_protein_low_complexity_regions",
  "arguments": { "proteinSequence": "ACDEFGHIKLMNPQRSTVWY" }
}
```

**Response:**
```json
{ "items": [] }
```
All 20 residues distinct ⇒ maximal complexity, no region.

## Performance

- **Time Complexity:** O(n) for the window scan, plus at most `maxTrim` passes over each raw segment.
- **Space Complexity:** O(number of regions).

## See Also

- [predict_low_complexity_seg](predict_low_complexity_seg.md) — the same SEG algorithm with the settings of the stand-alone
  `seg` program (ncbi-seg: trim limit 100, no limit on non-standard residues). This tool defaults to the BLAST+ settings
  (50 and 2), so the two can report different regions; `maxTrim: 100`, `maxNonStandardResidues: -1`,
  `compatibility: "seg"` gives those of `predict_low_complexity_seg`
- [find_low_complexity_regions](find_low_complexity_regions.md) — DNA low-complexity regions
