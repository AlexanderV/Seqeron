# reversal_distance

Exact reversal distance between two gene orders.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `reversal_distance` |
| **Method ID** | `ComparativeGenomics.CalculateReversalDistance` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Minimum number of reversals (inversions of a contiguous segment) that turns one gene order into the other.
Each genome is one chromosome: linear with fixed ends (default), or circular (`circular = true`), where rotations
and reflections are the same genome.

- `signed = false` (default): gene ids carry no strand. NP-hard; solved exactly by branch and bound, pruned with
  Caprara's alternating-cycle bound (linear programming relaxation). If the search budget is exhausted the call
  fails and the message gives the proven bounds.
- `signed = true`: the sign of each non-zero id is the gene's strand and a reversal flips it
  (Hannenhalli–Pevzner, `ComparativeGenomics.CalculateSignedReversalDistance`, linear time).
- `includeScenario = true`: also one optimal sorting scenario (`ComparativeGenomics.SortBySignedReversals`, or
  `ComparativeGenomics.SortByReversals` for unsigned genes), one item per reversal with the inverted positions and
  the gene order after it.

## Core Documentation Reference

- Source: [ComparativeGenomics.Reversals.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Reversals.cs)
- [Algorithm](../../../algorithms/Comparative_Genomics/Reversal_Distance.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `permutation1` | array of integer | Yes | Gene ids in order |
| `permutation2` | array of integer | Yes | Same genes, second order |
| `signed` | boolean | No (false) | Treat signs as gene strands |
| `circular` | boolean | No (false) | Both genomes are one circular chromosome |
| `includeScenario` | boolean | No (false) | Also return the reversals |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `distance` | integer | Number of reversals |
| `scenario` | array or null | `{ start, end, genome }` per reversal: 0-based inclusive positions (wrapping when `end < start` on a circle) and the order after it; null unless requested |

## Errors

| Code | Message |
|------|---------|
| 1001 | Permutation cannot be null |
| 1001 | Permutations must have the same length |
| 1001 | Repeated gene, different gene sets, or a zero id when `signed` |
| 1001 | Unsigned search budget exhausted (message gives the bounds) |

## Examples

### Example 1: Identical permutations

**User Prompt:**
> Reversal distance between [1,2,3,4] and itself.

**Expected Tool Call:**
```json
{
  "tool": "reversal_distance",
  "arguments": { "permutation1": [1, 2, 3, 4], "permutation2": [1, 2, 3, 4] }
}
```

**Response:**
```json
{ "distance": 0 }
```

### Example 2: Full reversal

**User Prompt:**
> Reversal distance between [1,2,3,4] and [4,3,2,1].

**Expected Tool Call:**
```json
{
  "tool": "reversal_distance",
  "arguments": { "permutation1": [1, 2, 3, 4], "permutation2": [4, 3, 2, 1] }
}
```

**Response:**
```json
{ "distance": 1 }
```
One reversal of the whole order.

### Example 3: Signed genomes

```json
{
  "tool": "reversal_distance",
  "arguments": { "permutation1": [-2, -3, 1, 6, -5, -4], "permutation2": [1, 2, 3, 4, 5, 6], "signed": true }
}
```

**Response:**
```json
{ "distance": 4 }
```

### Example 4: Circular chromosome with its scenario

```json
{
  "tool": "reversal_distance",
  "arguments": { "permutation1": [-5, 2, 3, 4, -1], "permutation2": [1, 2, 3, 4, 5], "signed": true, "circular": true, "includeScenario": true }
}
```

**Response:**
```json
{ "distance": 1, "scenario": [ { "start": 4, "end": 0, "genome": [1, 2, 3, 4, 5] } ] }
```
One reversal of the segment running from the last position to the first.

## Performance

- Signed: O(n); scenario O(n³).
- Unsigned: exponential worst case (NP-hard); random orders of up to about 80 genes are solved in a few seconds.

### Example 5: Unsigned scenario

```json
{
  "tool": "reversal_distance",
  "arguments": { "permutation1": [3, 2, 1, 4], "permutation2": [1, 2, 3, 4], "includeScenario": true }
}
```

**Response:**
```json
{ "distance": 1, "scenario": [ { "start": 0, "end": 2, "genome": [1, 2, 3, 4] } ] }
```

## See Also

- [detect_rearrangements](detect_rearrangements.md) — rearrangement breakpoints
- [find_syntenic_blocks](find_syntenic_blocks.md) — collinear gene runs
