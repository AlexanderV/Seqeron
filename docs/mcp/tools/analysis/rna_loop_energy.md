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

Hairpin loop when `p = q = -1`, otherwise the stack, bulge or interior loop between the closing pair (i, j) and the inner pair (p, q), i < p < q < j (0-based). It is the term the MFE evaluator uses for that loop (Turner 2004, incl. the closing pair's terminal AU/GU penalty for a hairpin); a hairpin of fewer than 3 nt returns the sentinel 100. Both pairs must be canonical (A·U, G·C, G·U). Oracle: ViennaRNA 2.7.2 `eval_hp_loop` / `eval_int_loop` (NNDB-precision parameters, 37 °C): GUACGAGUACGCUGU (2,12) hairpin = 6.15; CAUCACAGAUA (2,8,3,7) = −2.35; GCGCGUGCUGCACAU (2,12,4,10) = −0.4; GCACGCGUGUAC (2,9,3,8) = −2.24.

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

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `energy` | number | Loop free energy (kcal/mol) |

## Errors

| Code | Message |
|------|---------|
| 1002 | positions out of range or not ordered i < p < q < j, or temperature invalid |
| 1001 | rnaSequence empty, or a closing/inner pair is not canonical |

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
