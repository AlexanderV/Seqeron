# predict_transmembrane_helices

Transmembrane-helix prediction (Kyte-Doolittle), optionally with membrane topology (TopPred).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_transmembrane_helices` |
| **Method ID** | `ProteinMotifFinder.PredictTransmembraneHelices` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Predicts **transmembrane helices** from the Kyte-Doolittle hydropathy profile: a run
of sliding windows whose mean hydropathy is greater than `threshold` forms a TM segment. Each
segment reports the start and end residue (every residue covered by an above-threshold
window) and the peak window score. Neighbouring helices may merge into one segment.

With `method: "toppred"` the tool runs TopPred (von Heijne 1992) with its default parameters. `items` then holds the
candidate segments (score ≥ 1.0 certain, 0.6–1.0 putative) and `topologies` up to 16 arrangements, best first: the
side with more Lys and Arg is cytoplasmic. Use it for proteins known to be in the membrane; 43 % of 488 soluble human
proteins also get a certain segment. Neither method tells a signal peptide from a helix.

## Core Documentation Reference

- Source: [ProteinMotifFinder.cs#L1123](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs#L1123)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `windowSize` | integer | No | Sliding window size (default 19, ≥ 1) |
| `threshold` | number | No | Hydropathy threshold (default 1.6) |
| `method` | string | No | `kyte-doolittle` (default) or `toppred`; `toppred` ignores `windowSize` and `threshold` |
| `eukaryote` | boolean | No | TopPred only: eukaryotic protein (default false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | TM segments: `{ start, end, score }` |
| `topologies` | array or null | TopPred only: `{ segments, loops, chargeBias, nTerminus, cytExtDifference, nTerminalChargeDifference, probability }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Window size must be at least 1 |
| 1003 | Method must be 'kyte-doolittle' or 'toppred' |

## Examples

### Example 1: Single poly-Leu TM stretch

**User Prompt:**
> Predict TM helices in a D₁₀-L₂₀-D₁₀ sequence.

**Expected Tool Call:**
```json
{
  "tool": "predict_transmembrane_helices",
  "arguments": { "proteinSequence": "DDDDDDDDDDLLLLLLLLLLLLLLLLLLLLDDDDDDDDDD", "windowSize": 19, "threshold": 1.6 }
}
```

**Response:**
```json
{ "items": [ { "start": 5, "end": 34, "score": 3.8 } ] }
```
The internal poly-Leu stretch yields one TM segment spanning residues 5–34; the peak
window score is the KD value for Leu (3.8).

### Example 2: No hydrophobic segment

**User Prompt:**
> Predict TM helices in a poly-Asp peptide.

**Expected Tool Call:**
```json
{
  "tool": "predict_transmembrane_helices",
  "arguments": { "proteinSequence": "DDDDDDDDDDDDDDDDDDDD", "windowSize": 19, "threshold": 1.6 }
}
```

**Response:**
```json
{ "items": [] }
```

## Performance

- **Time Complexity:** O(n · windowSize).
- **Space Complexity:** O(number of segments).

## See Also

- [hydrophobicity_profile](hydrophobicity_profile.md) — the underlying KD profile
- [predict_signal_peptide](predict_signal_peptide.md) — signal peptide cleavage site
