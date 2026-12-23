# distance_matrix

Compute the symmetric pairwise distance matrix for a list of aligned sequences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Phylogenetics |
| **Tool Name** | `distance_matrix` |
| **Method ID** | `PhylogeneticAnalyzer.CalculateDistanceMatrix` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

**RNA.** `U` is read as `T`, so RNA (and mixed DNA/RNA) input gives the DNA distances.

## Description

Computes the symmetric `n × n` pairwise distance matrix for aligned sequences under the chosen substitution model (`PDistance` | `JukesCantor` | `Kimura2Parameter` | `Hamming`). The diagonal is zero and `d(i,j) = d(j,i)`. Gaps (`-`) and non-standard/ambiguous bases are skipped per column; case is ignored. 

**Non-finite values.** A pair without a finite distance is null in the matrix and listed once in nonFinitePairs (row < column, zero-based) as `undefined` (no comparable site) or `saturated` (JC69/K80); JSON has no NaN/Infinity.

**Options (ape `dist.dna`).** `completeDeletion`, `gammaShape` (JC69: `¾α((1−4p/3)^(−1/α) − 1)`; K80: `α(a₁^(−1/α) + ½a₂^(−1/α) − 3/2)/2`) and `variance` (PDistance `p(1−p)/L`; JC69 / K80 delta method). The gamma JC69 variance is the delta-method expression; ape 5.8 uses a different (inconsistent) exponent there.

## Core Documentation Reference

- Source: [PhylogeneticAnalyzer.cs#L199](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs#L199)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `alignedSequences` | array of string | Yes | Aligned sequences, equal length (≥1) |
| `method` | string | No | `PDistance` \| `JukesCantor` \| `Kimura2Parameter` \| `Hamming` (default `JukesCantor`) |
| `completeDeletion` | boolean | No | Complete deletion (ape `pairwise.deletion = FALSE`); default `false`. For a single pair it equals pairwise deletion |
| `gammaShape` | number | No | Shape α > 0 of gamma-distributed rates; `JukesCantor` / `Kimura2Parameter` only |
| `variance` | boolean | No | Also return the delta-method sampling variance; not for `Hamming` |

## Returns

| Field | Type | Description |
|-------|------|-------------|
| `matrix` | (number \| null)[][] | Symmetric `n × n` distance matrix; diagonal is zero |
| `nonFinitePairs` | object[] | `{row, column, status}` for each pair without a finite distance; empty when all are finite |
| `variances` | (number \| null)[][] | Only with `variance: true` |

## Errors

| Code | Message |
|------|---------|
| 1001 | At least one aligned sequence is required |
| 1002 | Sequences must have the same length |
| 1003 | Unknown distance method |
| 1004 | Invalid gamma shape, or a method without a gamma correction / variance estimator |

## Example

**User Prompt:**
> What are the Hamming distances between AAAA, AAAC and CCCC?

**Tool Call:**
```json
{
  "tool": "distance_matrix",
  "arguments": { "alignedSequences": ["AAAA", "AAAC", "CCCC"], "method": "Hamming" }
}
```

**Response:**
```json
{ "matrix": [[0, 1, 4], [1, 0, 3], [4, 3, 0]], "nonFinitePairs": [] }
```

`AAAA↔AAAC` differ at one site (1), `AAAA↔CCCC` at four (4), `AAAC↔CCCC` at three (3).

## References

- Jukes & Cantor (1969); Kimura (1980).
- [PhylogeneticAnalyzer.CalculateDistanceMatrix](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs#L199)

## See Also

- [pairwise_distance](pairwise_distance.md)
- [build_tree_from_matrix](build_tree_from_matrix.md)
