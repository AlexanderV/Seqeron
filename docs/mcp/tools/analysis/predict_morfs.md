# predict_morfs

Predict Molecular Recognition Features (MoRFs) within IDRs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_morfs` |
| **Method ID** | `DisorderPredictor.PredictMoRFs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Predicts **Molecular Recognition Features** (MoRFs) — short interaction-prone segments
within intrinsically disordered regions — as ordered "dips": maximal runs whose smoothed
TOP-IDP disorder score (21-residue window, Campen 2008) is below 0.5, flanked by a disordered
residue (score ≥ 0.5) on both sides (Cheng/Oldfield dip definition, PMC2570644), with length in
`[minLength, maxLength]` (default 10–70, Mohan et al. 2006). `score` = (0.5 − mean dip disorder) / 0.5.
This is a single-scale heuristic, not a trained predictor; the library also offers the published
ANCHOR2 method (`DisorderPredictor.PredictMoRFsAnchor2`) as the separate tool
[predict_morfs_anchor2](predict_morfs_anchor2.md) for callers holding the licensed IUPred2A parameter tables.

> Not gated: the tool uses only per-residue scores and runs under every LimitationPolicy mode.

## Core Documentation Reference

- Source: [DisorderPredictor.cs#L1010](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.cs#L1010)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Protein sequence (min length 1) |
| `minLength` | integer | No | Minimum MoRF length (default 10) |
| `maxLength` | integer | No | Maximum MoRF length (default 70) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | MoRFs `{ start, end, score }`; `score` is the **dip depth** (0.5 − mean TOP-IDP disorder over the dip) / 0.5, a monotone rescaling of the mean score in [0,1] — not a probability (for probabilities use ANCHOR2) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Examples

### Example 1: Ordered dip in disorder

**User Prompt:**
> Predict MoRFs in a poly-P sequence with a central hydrophobic poly-L stretch.

**Expected Tool Call:**
```json
{
  "tool": "predict_morfs",
  "arguments": { "sequence": "PPPP…(25) + LLLL…(30) + PPPP…(25)", "minLength": 10, "maxLength": 25 }
}
```

**Response:**
```json
{ "items": [ { "start": 29, "end": 50, "score": 0.275934 } ] }
```
The smoothed order dip over the L stretch (residues 29–50, 22 aa) embedded in disorder is a MoRF.

### Example 2: Ordered poly-L

**User Prompt:**
> Predict MoRFs in a 40-residue poly-leucine.

**Expected Tool Call:**
```json
{
  "tool": "predict_morfs",
  "arguments": { "sequence": "LLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLL" }
}
```

**Response:**
```json
{ "items": [] }
```
A fully ordered sequence has no IDR and therefore no MoRF.

## Performance

- **Time Complexity:** O(n · w), w = 21 (disorder window); the dip scan itself is O(n).
- **Space Complexity:** O(n).

## See Also

- [predict_disorder](predict_disorder.md)
- [predict_low_complexity_seg](predict_low_complexity_seg.md)
