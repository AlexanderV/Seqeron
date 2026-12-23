# pseudoknot_orders

Assign pseudoknot orders to RNA base pairs and render dot-bracket-letter notation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `pseudoknot_orders` |
| **Method ID** | `RnaSecondaryStructure.AssignPseudoknotOrders` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Order 0 is a **maximum-cardinality nested** (pseudoknot-free) subset of the pairs; the removed pairs are
processed again for order 1, and so on (biotite `structure.pseudoknots`, the Smit et al. 2008 optimal
removal applied iteratively). Pairs of equal order never cross. When several maximum subsets exist the one
keeping the 5'-most opening pair is chosen. `orderDotBracket` writes order *k* with the *k*-th family of
`() [] {} <> Aa Bb …` (Antczak et al. 2018 DBL notation). `dotBracket` is the ViennaRNA 2.7.2
`vrna_db_from_ptable` rendering (5'→3' first-fit passes over the same families) — it can differ from the
order string, e.g. when the larger helix opens 3' of a smaller crossing one.

The number of orders is an upper bound on the minimum decomposition count (the chromatic number of the
crossing graph). `minimumLayers` returns that minimum exactly (`RnaSecondaryStructure.MinimumPseudoknotLayers`) with one
layer per pair in `minimumLayerAssignment` (`AssignMinimumPseudoknotLayers`; pairs of one layer never cross).
Fast paths: no crossing (1 layer), bipartite crossing graph (2 layers); otherwise exact DSATUR-style branch and bound with
a clique lower bound. Colouring circle graphs is NP-complete for k >= 4 (Unger 1988), so dense adversarial inputs with a
large gap between clique number and chromatic number can be slow; typical RNA structures are instant.
The two assignments serve different purposes: `orders` keeps the biggest nested set at order 0, `minimumLayerAssignment`
minimises the number of layers (e.g. pairs (0,4),(1,12),(2,6),(3,10),(8,13),(9,14): 4 orders, 3 minimum layers).

## Core Documentation Reference

- Source: [RnaSecondaryStructure.cs#L2251](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs#L2251)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `basePairs` | object[] | Yes | Base pairs: `{ position1, position2, base1, base2, type }` (0-based, either orientation) |
| `length` | integer | Yes | Structure length; every position must be `< length` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `orders` | int[] | Order of each input pair (index-aligned) |
| `orderDotBracket` | string | Dot-bracket-letter string by order |
| `dotBracket` | string | ViennaRNA `vrna_db_from_ptable` rendering |
| `minimumLayers` | int | Exact minimum number of nested layers (0 for no pairs) |
| `minimumLayerAssignment` | int[] | Layer (0..minimumLayers-1) of each input pair, index-aligned |

## Errors

| Code | Message | When |
|------|---------|------|
| 1001 | The structure needs more than 30 bracket families (ViennaRNA's limit). | more than 30 bracket families needed |
| 1001 | Base pairs cannot contain a null element | a basePairs element is null |
| 1001 | Unknown base pair type: {type} | a basePairs item has a type other than WatsonCrick, Wobble or NonCanonical |
| 1002 | length ('{value}') must be a non-negative value. | length < 0 |
| 1001 | Base pair ({i},{j}) pairs a position with itself. | a pair has position1 = position2 |
| 1001 | Base pair ({i},{j}) lies outside [0, {length}). | a position is negative or >= length |
| 1001 | Base pair ({i},{j}) reuses a position that is already paired; a secondary structure pairs each base at most once. | a position occurs in two pairs |
| 1001 | The structure needs more than 30 pseudoknot orders. | more than 30 pseudoknot orders needed |
| 1002 | Array dimensions exceeded supported range. | length near 2147483647 (exceeds the largest array) |

## Examples

### Example 1: biotite docstring example "ABCbac"

**Input:** pairs `(0,4)`, `(1,3)`, `(2,5)`, `length` 6 →
**Response:** `{ "orders": [0,0,1], "orderDotBracket": "(([))]", "dotBracket": "(([))]", "minimumLayers": 2, "minimumLayerAssignment": [0,0,1] }`

### Example 2: larger 3' helix

**Input:** pairs `(0,6)`, `(2,10)`, `(3,9)`, `(4,8)`, `length` 12 →
`orders` `[1,0,0,0]`, `orderDotBracket` `[.(((.].))).`, `dotBracket` `(.[[[.).]]].` (= `RNA.db_from_ptable`).

## Performance

- **Time:** orders O(K·m²) for m = 2·pairs and K orders; **Space:** O(m²) (interval DP per layer). `dotBracket`: O(F·n). `minimumLayers`: O(m²) crossing graph + exact colouring (exponential worst case).

## See Also

- [detect_pseudoknots](detect_pseudoknots.md)
- [parse_dot_bracket](parse_dot_bracket.md)
