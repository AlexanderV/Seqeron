# annotate_histone_modifications

Annotate intervals with predicted chromatin state from a histone mark and signal level.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `annotate_histone_modifications` |
| **Method ID** | `EpigeneticsAnalyzer.AnnotateHistoneModifications` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Labels each input interval with the chromatin state implied by its single histone mark. A mark with signal below the
caller's `presenceThreshold` (ChromHMM present/absent binarization, `-g signalthresh` semantics; Ernst & Kellis 2012; required, no default - the former unsourced 0.5 was removed, audit R3-A7.2) is `LowSignal`. Otherwise the
`method` decides:

- **`Roadmap18` (default)** — the region's single mark is expanded to the model's mark vector (that mark present, every other
  absent) and decoded with the published Roadmap 18-state ChromHMM model (stationary prior), collapsed to the nine-class
  summary. Single-mark calls (numpy-verified): H3K4me3 → TssFlnk (ActivePromoter), H3K4me1 → EnhWk (WeakEnhancer), H3K27ac →
  EnhA2 (ActiveEnhancer), H3K36me3 → Tx (Transcribed), H3K27me3 → ReprPC (Repressed), H3K9me3 → ZNF/Rpts (ZnfRepeats; a near tie
  with Het, 0.4412 vs 0.4156). A mark that is not in the model (e.g. H3K9ac) carries no information → `LowSignal`.
- `Roadmap15` — the 15-state core-marks model: H3K4me3 → TssA, H3K4me1 → Enh, H3K36me3 → Tx, H3K27me3 → ReprPC,
  H3K9me3 → Het; H3K27ac is not a mark of this model → `LowSignal`.

The unsourced single-mark `SignatureTable` (incl. H3K9ac → ActivePromoter) was **retired** (R2-A7.3); it is no longer accepted.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L1055](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L1055)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `modifications` | array | Yes | List of `{ start, end, mark, signal }` intervals |
| `presenceThreshold` | number | Yes | A mark is present when its signal is `>=` this value (no default) |
| `method` | string | No | `Roadmap18` (default) or `Roadmap15` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `annotations` | array | Per-interval `{ start, end, mark, signal, predictedState }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | modifications cannot be null |
| — | `method` is not `Roadmap18` / `Roadmap15` (`ArgumentException`) |

## Examples

### Example 1: Active promoter mark

**Expected Tool Call:**
```json
{
  "tool": "annotate_histone_modifications",
  "arguments": { "modifications": [ { "start": 0, "end": 100, "mark": "H3K4me3", "signal": 0.9 } ], "presenceThreshold": 0.5 }
}
```

**Response:**
```json
{ "annotations": [ { "start": 0, "end": 100, "mark": "H3K4me3", "signal": 0.9, "predictedState": "ActivePromoter" } ] }
```

### Example 2: Below-threshold mark is LowSignal

**Response:**
```json
{ "annotations": [ { "start": 0, "end": 100, "mark": "H3K4me3", "signal": 0.3, "predictedState": "LowSignal" } ] }
```

## Performance

- **Time Complexity:** O(n) in number of intervals
- **Space Complexity:** O(n)

## See Also

- [predict_chromatin_state](predict_chromatin_state.md) - Combine multiple marks into one state
- [find_accessible_regions](find_accessible_regions.md) - ATAC-seq-like accessible peaks
