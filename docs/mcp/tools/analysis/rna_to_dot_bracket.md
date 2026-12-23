# rna_to_dot_bracket

Render a base-pair set as dot-bracket(-letter) notation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `rna_to_dot_bracket` |
| **Method ID** | `RnaSecondaryStructure.ToDotBracket` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Inverse of `parse_dot_bracket`. Bracket families are assigned exactly as ViennaRNA 2.7.2 `vrna_db_from_ptable`: repeated 5'→3' passes, a pair takes the current family when it nests inside the pairs already opened in that pass, otherwise it is deferred; families in the order `() [] {} <> Aa … Zz`. Pairs may be given in either orientation. Self-pairs, positions outside `[0, length)`, a position used by two pairs and structures needing more than 30 families are rejected (ViennaRNA would silently drop the excess pairs). Oracle: pairs (0,4),(1,3),(2,5) on length 6 → `(([))]` (`RNA.db_from_ptable`).

## Core Documentation Reference

- Source: [RnaSecondaryStructure.cs#L2089](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs#L2089)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `basePairs` | object[] | Yes | `{ position1, position2 }`, 0-based, either orientation |
| `length` | integer | Yes | Structure length; every position must be `< length` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `dotBracket` | string | Dot-bracket string of `length` characters |

## Errors

| Code | Message | When |
|------|---------|------|
| 1001 | Base pairs cannot contain a null element | a basePairs element is null |
| 1002 | length ('{value}') must be a non-negative value. | length < 0 |
| 1001 | Base pair ({i},{j}) pairs a position with itself. | a pair has position1 = position2 |
| 1001 | Base pair ({i},{j}) lies outside [0, {length}). | a position is negative or >= length |
| 1001 | Base pair ({i},{j}) reuses a position that is already paired; a secondary structure pairs each base at most once. | a position occurs in two pairs |
| 1001 | The structure needs more than 30 bracket families (ViennaRNA's limit). | more than 30 bracket families needed |
| 1002 | Array dimensions exceeded supported range. | length near 2147483647 (exceeds the largest array) |

## Examples

### Example 1: Pseudoknot

```json
{ "tool": "rna_to_dot_bracket", "arguments": { "basePairs": [ { "position1": 0, "position2": 4 }, { "position1": 1, "position2": 3 }, { "position1": 2, "position2": 5 } ], "length": 6 } }
```

**Response:** `{ "dotBracket": "(([))]" }`.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## See Also

- [parse_dot_bracket](parse_dot_bracket.md)
- [pseudoknot_orders](pseudoknot_orders.md)
