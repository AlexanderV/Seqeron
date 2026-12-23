# predict_coiled_coils

Coiled-coil regions of a protein by the COILS method.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_coiled_coils` |
| **Method ID** | `ProteinMotifFinder.PredictCoiledCoils` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Predicts coiled-coil regions with COILS (Lupas et al. 1991), with the numbers of the `ncoils` program. Each window is
scored by how well its residues fit the residue frequencies of known coiled coils at heptad positions a-g; the best score
of a residue is converted to a probability. Regions are runs of residues with probability ≥ `threshold`; `score` is the
highest probability in the region.

Highly charged or Gln-rich sequence without a hydrophobic core can score high. Run the tool again with
`weightCorePositions=true`: a region that disappears is suspect. Method, parameters and error rates:
[Coiled_Coil_Prediction.md](../../../algorithms/ProteinMotif/Coiled_Coil_Prediction.md).

## Core Documentation Reference

- Source: [ProteinMotifFinder.CoiledCoils.cs#L168](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.CoiledCoils.cs#L168)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `windowSize` | integer | No | 14, 21 or 28 (default 28) |
| `threshold` | number | No | Lowest coiled-coil probability of a region's residues (default 0.5) |
| `matrix` | string | No | `MTIDK` (default) or `MTK` (the 1991 paper) |
| `weightCorePositions` | boolean | No | Weight positions a and d 2.5 times (default false) |
| `scoreAllRegisters` | boolean | No | Score each window in all seven registers, as EMBOSS pepcoil; predicts more and longer regions (default false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | Coiled-coil regions: `{ start, end, score }`, 0-based inclusive; `score` = highest probability |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Window size must be 14, 21 or 28 |
| 1003 | Matrix must be 'MTIDK' or 'MTK' |

## Examples

### Example 1: GCN4 leucine zipper

**User Prompt:**
> Is the GCN4 leucine zipper a coiled coil?

**Expected Tool Call:**
```json
{
  "tool": "predict_coiled_coils",
  "arguments": { "proteinSequence": "RMKQLEDKVEELLSKNYHLENEVARLKKLVGER", "windowSize": 28, "threshold": 0.5 }
}
```

**Response:**
```json
{ "items": [ { "start": 1, "end": 28, "score": 0.9999775069 } ] }
```
ncoils gives the same residues (2-29, 1-based) a score of 1.758 and P = 1.000.

### Example 2: No coiled coil

**User Prompt:**
> Predict coiled coils in a poly-glycine peptide.

**Expected Tool Call:**
```json
{
  "tool": "predict_coiled_coils",
  "arguments": { "proteinSequence": "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG", "windowSize": 28, "threshold": 0.5 }
}
```

**Response:**
```json
{ "items": [] }
```

## Performance

- **Time Complexity:** O(n · windowSize).
- **Space Complexity:** O(number of regions).

## See Also

- [coiled_coil_profile](coiled_coil_profile.md) — score, probability and heptad position per residue
- [predict_transmembrane_helices](predict_transmembrane_helices.md) — TM helix prediction
- [find_protein_motifs](find_protein_motifs.md) — leucine-zipper and other motifs
