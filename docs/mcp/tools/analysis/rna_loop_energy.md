# rna_loop_energy

Free energy of the single degree-2 loop closed by a base pair, by positions.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `rna_loop_energy` |
| **Method ID** | `RnaSecondaryStructure.CalculateLoopEnergy` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Hairpin loop when `p = q = -1`, otherwise the stack, bulge or interior loop between the closing pair (i, j) and the inner pair (p, q), i < p < q < j (0-based). It is the term the MFE evaluator uses for that loop (Turner 2004 unless `model` says turner1999, incl. the closing pair's terminal AU/GU penalty for a hairpin); a hairpin of fewer than 3 nt returns the sentinel 100. Both pairs must be canonical (A·U, G·C, G·U). Oracle: ViennaRNA 2.7.2 `eval_hp_loop` / `eval_int_loop` (NNDB-precision parameters, 37 °C): GUACGAGUACGCUGU (2,12) hairpin = 6.15; CAUCACAGAUA (2,8,3,7) = −2.35; GCGCGUGCUGCACAU (2,12,4,10) = −0.4; GCACGCGUGUAC (2,9,3,8) = −2.24.

## Core Documentation Reference

- Source: [RnaSecondaryStructure.cs#L849](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs#L849)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rnaSequence` | string | Yes | RNA sequence |
| `i` | integer | Yes | 0-based 5' position of the closing pair |
| `j` | integer | Yes | 0-based 3' position of the closing pair (> i) |
| `p` | integer | No | 5' position of the inner pair, or -1 for a hairpin (default -1) |
| `q` | integer | No | 3' position of the inner pair, or -1 for a hairpin (default -1) |
| `temperature` | number | No | Kelvin, default 310.15 |
| `model` | string | No | Nearest-neighbour parameter set: turner2004 (default) or turner1999 (Mathews et al. 1999 free energies from the NNDB with ViennaRNA 2.x loop rules; close to, but not identical with, ViennaRNA's rna_turner1999 set). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `energy` | number | Loop free energy (kcal/mol) |

## Errors

| Code | Message | When |
|------|---------|------|
| 1002 | Unknown energy model '{model}'; expected turner2004 or turner1999. | model is not turner2004 or turner1999 |
| 1001 | Sequence cannot be null or empty | the sequence is null or empty |
| 1002 | Closing pair ({i},{j}) must satisfy 0 <= i < j < {n}. | closing pair out of range or i >= j |
| 1002 | Inner pair ({p},{q}) must satisfy {i} < p < q < {j} (or p = q = -1 for a hairpin loop). | inner pair not strictly inside the closing pair |
| 1001 | Closing pair ({i},{j}) is not a canonical pair. | bases at i, j cannot pair |
| 1001 | Inner pair ({p},{q}) is not a canonical pair. | bases at p, q cannot pair |
| 1002 | Temperature must be a positive finite number (Kelvin). | temperature <= 0, NaN or infinite |

## Examples

### Example 1: hairpin loop

```json
{ "tool": "rna_loop_energy", "arguments": { "rnaSequence": "GUACGAGUACGCUGU", "i": 2, "j": 12 } }
```

**Response:** `{ "energy": 6.15 }` (ViennaRNA `eval_hp_loop`: 6.15).

## Performance

- **Time Complexity:** O(n) (sequence encoding) + O(1) loop term.
- **Space Complexity:** O(n).

## See Also

- [rna_structure_energy](rna_structure_energy.md)
- [hairpin_loop_energy](hairpin_loop_energy.md)
- [internal_loop_energy](internal_loop_energy.md)
