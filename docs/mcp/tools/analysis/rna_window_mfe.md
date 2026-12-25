# rna_window_mfe

Minimum free energy of every window of an RNA sequence in one pass.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `rna_window_mfe` |
| **Method ID** | `RnaSecondaryStructure.CalculateWindowMfe` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Windows (start, length) with start = 0, step, 2·step, … and minWindow ≤ length ≤ maxWindow that lie inside the sequence; each `freeEnergy` equals the MFE of that window (`rna_mfe_structure` with the same `model`; default Turner 2004, dangles d2). Ordered by start then length. At most `maxWindows` windows are returned; `truncated` is true when more exist. Oracle: ViennaRNA 2.7.2 `fold_compound(window).mfe()` with the NNDB-precision parameter file at 37 °C: for GGGGAAAACCCCAUAUGGGAAACCCAUAUAGCGCAAUUGCGC window (0,12) = −5.28, (0,20) = −6.98, (10,12) = −0.46, (10,20) = −7.11, (20,12) = (20,20) = 0, (30,12) = −5.1.

## Core Documentation Reference

- Source: [RnaSecondaryStructure.WindowMfe.cs#L148](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.WindowMfe.cs#L148)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rnaSequence` | string | Yes | RNA sequence (T read as U, case-insensitive) |
| `minWindow` | integer | Yes | Shortest window length (>= 1) |
| `maxWindow` | integer | Yes | Longest window length |
| `step` | integer | No | Distance between window starts (>= 1, default 1) |
| `minLoopSize` | integer | No | Minimum hairpin loop size (default 3; smaller clamped) |
| `temperature` | number | No | Kelvin, default 310.15 |
| `maxWindows` | integer | No | Maximum windows returned (>= 1, default 1000) |
| `model` | string | No | Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 free energies from the NNDB with ViennaRNA 2.x loop rules; close to, but not identical with, ViennaRNA's rna_turner1999 set). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `windows` | array | Items {start, length, freeEnergy} ordered by start then length |
| `truncated` | boolean | True when more than maxWindows windows exist |

## Errors

| Code | Message | When |
|------|---------|------|
| 1002 | Unknown energy model '{model}'; expected turner2004 or turner1999. | model is not turner2004 or turner1999 |
| 1001 | Sequence cannot be null or empty | the sequence is null or empty |
| 1002 | minWindow ('{value}') must be greater than or equal to '1'. | minWindow < 1 |
| 1002 | step ('{value}') must be greater than or equal to '1'. | step < 1 |
| 1002 | maxWindows ('{value}') must be greater than or equal to '1'. | maxWindows < 1 |
| 1002 | Temperature must be a positive finite number (Kelvin). | temperature <= 0, NaN or infinite |
| 1001 | The input is too long for this quadratic-memory computation: a {rows} × {width} table exceeds the largest array ({max} elements). | sequence longer than 46340 nt and maxWindow above 23170 |

## Examples

### Example 1: every window length from 12 to 20 nt, every 10th start

```json
{ "tool": "rna_window_mfe", "arguments": { "rnaSequence": "GGGGAAAACCCCAUAUGGGAAACCCAUAUAGCGCAAUUGCGC", "minWindow": 12, "maxWindow": 20, "step": 10 } }
```

**Response (excerpt):** `{ "windows": [ {"start":0,"length":12,"freeEnergy":-5.28}, … ], "truncated": false }`

## Performance

- **Time Complexity:** O(n·L³) (n sequence length, L = maxWindow); sequences > ~1000 nt are processed in overlapping chunks (bounded memory).
- **Space Complexity:** O(min(n,1024)²) plus the returned windows (≤ maxWindows).

## See Also

- [rna_mfe_structure](rna_mfe_structure.md)
- [rna_windowed_accessibility](rna_windowed_accessibility.md)
