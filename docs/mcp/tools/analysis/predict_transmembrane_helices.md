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

With `method: "toppred"` the tool runs TopPred (von Heijne 1992); the defaults are those of the program. `items` then
holds the candidate segments (score ≥ `certainCutoff` certain, else putative) and `topologies` the arrangements with all
certain and any choice of putative segments, best first: the side with more Lys and Arg is cytoplasmic. At most
`maxTopologies` are returned; `topologyCount` is the number found and `topologiesTruncated` tells that some were left out.
More than 10 putative segments give no topologies (`topologyCount` 0), as in TopPred; raise `putativeCutoff` then. Use it for proteins known to be in the membrane; 43 % of 488 soluble human
proteins also get a certain segment. Neither method tells a signal peptide from a helix.

## Core Documentation Reference

- Source: [ProteinMotifFinder.cs#L1289](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs#L1289)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `windowSize` | integer | No | Sliding window size (default 19, ≥ 1) |
| `threshold` | number | No | Hydropathy threshold (default 1.6) |
| `method` | string | No | `kyte-doolittle` (default) or `toppred`; `toppred` ignores `windowSize` and `threshold` |
| `eukaryote` | boolean | No | TopPred only: eukaryotic protein (default false) |
| `certainCutoff` | number | No | TopPred only: score from which a segment is certain (default 1.0) |
| `putativeCutoff` | number | No | TopPred only: score above which a segment is a candidate; not above `certainCutoff` (default 0.6) |
| `coreWindow` | integer | No | TopPred only: length of the fully weighted window core (default 11) |
| `wedgeWindow` | integer | No | TopPred only: length of each triangular window flank; 0 = rectangular window. A segment is `coreWindow` + 2 · `wedgeWindow` residues long (default 5) |
| `minSegmentSpacing` | integer | No | TopPred only: fewest residues between two segments; of two closer peaks the higher is kept (default 2) |
| `criticalLoopLength` | integer | No | TopPred only: longest loop whose Lys+Arg content counts for the orientation (default 60) |
| `scale` | string | No | TopPred only: hydrophobicity scale: `GES`, `GVH` (von Heijne 1992) or `KD` (Kyte-Doolittle). The default cutoffs are for GES (default `GES`) |
| `maxTopologies` | integer | No | TopPred only: most topologies returned (at most 1024 exist) (default 16) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | TM segments: `{ start, end, score }`; with TopPred also `isCertain` and `probability` (1 for a certain segment, else its place between the two cutoffs) |
| `topologies` | array or null | TopPred only: `{ segments, loops, chargeBias, nTerminus, cytExtDifference, nTerminalChargeDifference, probability }`, best first |
| `topologies[].loops` | array | `{ start, end, lysArgCount, side, cytExtDistance }`; `cytExtDistance` compares the loop composition with known domains, negative = cytoplasmic. Meaningful for long loops only |
| `topologyCount` | integer or null | TopPred only: number of topologies found |
| `topologiesTruncated` | boolean or null | TopPred only: `topologies` holds fewer than `topologyCount` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Window size must be at least 1 |
| 1003 | Method must be 'kyte-doolittle' or 'toppred' |
| 1004 | Scale must be 'GES', 'GVH' or 'KD' |
| 1005 | A TopPred parameter is out of range |
| 1006 | `threshold` must be a number (Kyte-Doolittle; NaN is rejected) |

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

### Example 3: Topology with TopPred

**User Prompt:**
> Which side of the membrane is the N-terminus of this protein on?

**Expected Tool Call:**
```json
{
  "tool": "predict_transmembrane_helices",
  "arguments": { "proteinSequence": "MKIKTGARILALSALTTMMFSASALAKIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPD", "method": "toppred" }
}
```

**Response:**
```json
{
  "items": [ { "start": 7, "end": 27, "score": 1.6291666666666667, "isCertain": true, "probability": 1 } ],
  "topologies": [
    {
      "segments": [ { "start": 7, "end": 27, "score": 1.6291666666666667, "isCertain": true, "probability": 1 } ],
      "loops": [
        { "start": 0, "end": 6, "lysArgCount": 3, "side": "Extracytoplasmic", "cytExtDistance": -0.2204851895823019 },
        { "start": 28, "end": 66, "lysArgCount": 7, "side": "Cytoplasmic", "cytExtDistance": 0.49023681049641077 }
      ],
      "chargeBias": -4, "nTerminus": "Extracytoplasmic", "cytExtDifference": 0, "nTerminalChargeDifference": 3, "probability": 1
    }
  ],
  "topologyCount": 1,
  "topologiesTruncated": false
}
```
TopPred 1.10 prints the same segment and topology. The protein is the start of maltose-binding protein: the segment is its
signal peptide, not a helix.

## Performance

- **Time Complexity:** O(n · windowSize).
- **Space Complexity:** O(number of segments).

## See Also

- [hydrophobicity_profile](hydrophobicity_profile.md) — the underlying KD profile
- [predict_signal_peptide](predict_signal_peptide.md) — signal peptide cleavage site
