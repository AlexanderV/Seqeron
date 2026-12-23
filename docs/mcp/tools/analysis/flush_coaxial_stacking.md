# flush_coaxial_stacking

Coaxial stacking energy for two flush RNA helices.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `flush_coaxial_stacking` |
| **Method ID** | `RnaSecondaryStructure.CalculateFlushCoaxialStacking` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Returns the **flush coaxial stacking energy** (kcal/mol) for two RNA helices stacked
end-to-end with no intervening unpaired bases: the Turner 2004 Watson-Crick / G-U helical stack
of pair (`base5_1`, `base3_1`) followed by pair (`base5_2`, `base3_2`) on the continuous strand, as
though there were no backbone break (NNDB "Coaxial Stacking" §8.2; §8.4 example A·U followed by C·G =
−2.24). Case-insensitive, T read as U; a non-canonical pair returns 0.

## Core Documentation Reference

- Source: [RnaSecondaryStructure.cs#L1029](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs#L1029)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `base5_1` | string | Yes | 5' base of first helix end |
| `base3_1` | string | Yes | 3' base of first helix end |
| `base5_2` | string | Yes | 5' base of second helix end |
| `base3_2` | string | Yes | 3' base of second helix end |
| `temperature` | number | No | Absolute temperature in Kelvin (default 310.15 = 37 °C); the helical stack is rescaled with its enthalpy, ΔG(T) = ΔH − (ΔH − ΔG₃₇)·T/310.15 (NNDB: A·U followed by C·G, ΔH −11.40) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `energy` | number | Coaxial stacking energy (kcal/mol) |

## Errors

| Code | Message | When |
|------|---------|------|
| 1001 | Expected a single character (length-1 string). | a single-base argument is null, empty or longer than one character |
| 1002 | Temperature must be a positive finite number (Kelvin). | temperature <= 0, NaN or infinite |

## Examples

### Example 1: GC onto CG

**User Prompt:**
> Flush coaxial stacking energy of GC onto CG.

**Expected Tool Call:**
```json
{ "tool": "flush_coaxial_stacking", "arguments": { "base5_1": "G", "base3_1": "C", "base5_2": "C", "base3_2": "G" } }
```

**Response:**
```json
{ "energy": -3.42 }
```
The most stable Watson-Crick stack (GC/CG).

## Performance

- **Time Complexity:** O(1).
- **Space Complexity:** O(1).

## See Also

- [mismatch_coaxial_stacking](mismatch_coaxial_stacking.md)
- [multibranch_loop_energy](multibranch_loop_energy.md)
