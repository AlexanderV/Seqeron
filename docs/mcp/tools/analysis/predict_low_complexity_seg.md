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
separate). Each segment is labelled by its dominant residue(s) (e.g. `Q-rich`; a repository
extension). Coordinates are 0-based inclusive; residues other than the 20 amino acids keep
their position and do not enter the composition. `find_protein_low_complexity_regions` is a
different, window-run-only method that does not trim.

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

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | `{ start, end, type }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| — | `triggerWindow` below 1 is rejected (out of range) |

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
{ "items": [ { "start": 0, "end": 25, "type": "Q-rich" } ] }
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
{ "items": [ { "start": 0, "end": 19, "type": "Q-rich" }, { "start": 80, "end": 99, "type": "A-rich" } ] }
```

## Performance

- **Time Complexity:** O(n · window) for the scan plus O(t · L) per raw segment of length L for the trim (t <= 100).
- **Space Complexity:** O(n).

## See Also

- [find_protein_low_complexity_regions](find_protein_low_complexity_regions.md)
- [predict_disorder](predict_disorder.md)
