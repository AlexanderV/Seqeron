# predict_low_complexity_seg

SEG low-complexity regions in a protein.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_low_complexity_seg` |
| **Method ID** | `DisorderPredictor.PredictLowComplexityRegions` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds **low-complexity protein regions** with the SEG algorithm (Wootton & Federhen
1993/1996), segment-identical to the original `seg` program (`ncbi-seg`): windows with
Shannon entropy <= K1 trigger, the raw segment extends over windows with entropy <= K2, is
trimmed to the sub-segment of minimal compositional probability P0 (at most 100 residues),
the left remainder is searched again and overlapping segments are merged (adjacent ones stay
separate). Each segment carries its `complexity`: the Shannon entropy (bits/residue) of the whole segment, the
`complexity=` value of the `seg -l` header (the earlier unsourced "X-rich" dominant-residue label was removed, audit R5-A3;
checked against the compiled `seg` on 12 sequences / 30 segments). Coordinates are 0-based inclusive; residues other than the 20 amino acids keep
their position and do not enter the composition. The tool calls the `SegOptions` overload
`DisorderPredictor.PredictLowComplexityRegions(sequence, options, minLength)` with `SegOptions.NcbiSeg` (maxTrim 100, no limit on
non-standard residues) plus the parameters above. `find_protein_low_complexity_regions` runs the same SEG algorithm
(`BlastSeg.FindSegments`) with the BLAST+ `segmasker` defaults (maxTrim 50, at most 2 non-standard residues) and a
`compatibility` switch, and reports the same per-region entropy: one algorithm, two entry points.

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L834](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L834)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence (min length 1) |
| `triggerWindow` | integer | No | Trigger window length (default 12) |
| `triggerThreshold` | number | No | K1 trigger entropy threshold in bits (default 2.2) |
| `extensionThreshold` | number | No | K2 extension entropy threshold in bits (default 2.5) |
| `minLength` | integer | No | Minimum reported region length (default 1) |
| `maxTrim` | integer | No | Trim limit in residues (`seg -t`, default 100); 0 or 1 switch the trim off |
| `mergeOverlaps` | boolean | No | `false`: report overlapping segments one by one (`seg -o`); default `true` merges them |
| `minHighComplexityLength` | integer | No | Minimum length of a high-complexity segment (`seg -m`, default 0); shorter ones are merged into the adjacent regions; ignored when `mergeOverlaps` is `false` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | `{ start, end, complexity }`: 0-based inclusive span and Shannon entropy (bits/residue) of the segment |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| — | `triggerWindow` below 1, `maxTrim` or `minHighComplexityLength` below 0 are rejected (out of range); `triggerThreshold` / `extensionThreshold` NaN or infinite are rejected (`ArgumentOutOfRangeException`) |

## Examples

### Example 1: Poly-Q region

**User Prompt:**
> Find low-complexity regions in a 26-residue poly-glutamine.

**Expected Tool Call:**
```json
{
  "tool": "predict_low_complexity_seg",
  "arguments": { "sequence": "QQQQQQQQQQQQQQQQQQQQQQQQQQ" }
}
```

**Response:**
```json
{ "items": [ { "start": 0, "end": 25, "complexity": 0 } ] }
```

### Example 2: High complexity

**User Prompt:**
> Low-complexity regions in a sequence with all 20 residues repeated?

**Expected Tool Call:**
```json
{
  "tool": "predict_low_complexity_seg",
  "arguments": { "sequence": "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY" }
}
```

**Response:**
```json
{ "items": [] }
```

### Example 3: Trimming to the biased core

Two homopolymer runs around a 60-residue diverse spacer:

**Expected Tool Call:**
```json
{
  "tool": "predict_low_complexity_seg",
  "arguments": { "sequence": "QQQQQQQQQQQQQQQQQQQQACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYAAAAAAAAAAAAAAAAAAAA" }
}
```

**Response:**
```json
{ "items": [ { "start": 0, "end": 19, "complexity": 0 }, { "start": 80, "end": 99, "complexity": 0 } ] }
```

### Example 4: `seg -m` (merge short high-complexity segments)

The construct of Example 3 with `minHighComplexityLength` 61 (the 60-residue spacer is shorter than 61, as `seg -m 61`):

**Expected Tool Call:**
```json
{
  "tool": "predict_low_complexity_seg",
  "arguments": { "sequence": "QQQQQQQQQQQQQQQQQQQQACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYAAAAAAAAAAAAAAAAAAAA", "minHighComplexityLength": 61 }
}
```

**Response:**
```json
{ "items": [ { "start": 0, "end": 99, "complexity": 3.7071379395990744 } ] }
```

## Performance

- **Time Complexity:** O(n · window) for the scan plus O(t · L) per raw segment of length L for the trim (t <= 100).
- **Space Complexity:** O(n).

## See Also

- [find_protein_low_complexity_regions](find_protein_low_complexity_regions.md)
- [predict_disorder](predict_disorder.md)
