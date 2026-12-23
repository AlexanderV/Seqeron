# pairwise_distance

Evolutionary distance between two aligned sequences under a chosen substitution model.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Phylogenetics |
| **Tool Name** | `pairwise_distance` |
| **Method ID** | `PhylogeneticAnalyzer.CalculatePairwiseDistance` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

**RNA.** `U` is read as `T`, so RNA (and mixed DNA/RNA) input gives the DNA distances.

## Description

Calculates the distance between two equal-length aligned sequences:

- **Hamming** — raw count of differing sites.
- **PDistance** — proportion of differing sites (`differences / comparable sites`).
- **JukesCantor** (JC69) — `d = -3/4 · ln(1 - 4p/3)`; saturated when `p ≥ 0.75`.
- **Kimura2Parameter** (K80) — `d = -1/2 · ln((1 - 2S - V) · √(1 - 2V))`, distinguishing transitions (S) from transversions (V); saturated when a logarithm argument is not positive.

**Non-finite values.** JSON has no NaN/Infinity: a distance without a finite value is null, with status `undefined` (no comparable site, i.e. every column has a gap or a base other than A/C/G/T/U: PDistance, JukesCantor, Kimura2Parameter; Hamming is 0) or `saturated` (JukesCantor p >= 0.75, or a non-positive Kimura2Parameter logarithm argument).

Gaps (`-`) and non-standard/ambiguous bases are skipped; case is ignored.

**Options (ape `dist.dna`).** `completeDeletion`, `gammaShape` (JC69: `¾α((1−4p/3)^(−1/α) − 1)`; K80: `α(a₁^(−1/α) + ½a₂^(−1/α) − 3/2)/2`) and `variance` (PDistance `p(1−p)/L`; JC69 / K80 delta method). The gamma JC69 variance is the delta-method expression; ape 5.8 uses a different (inconsistent) exponent there.

## Core Documentation Reference

- Source: [PhylogeneticAnalyzer.cs#L223](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs#L223)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `seq1` | string | Yes | First aligned sequence |
| `seq2` | string | Yes | Second aligned sequence (same length as `seq1`) |
| `method` | string | No | `PDistance` \| `JukesCantor` \| `Kimura2Parameter` \| `Hamming` (default `JukesCantor`) |
| `completeDeletion` | boolean | No | Complete deletion (ape `pairwise.deletion = FALSE`); default `false`. For a single pair it equals pairwise deletion |
| `gammaShape` | number | No | Shape α > 0 of gamma-distributed rates; `JukesCantor` / `Kimura2Parameter` only |
| `variance` | boolean | No | Also return the delta-method sampling variance; not for `Hamming` |

## Returns

| Field | Type | Description |
|-------|------|-------------|
| `distance` | number \| null | The evolutionary distance; `null` when undefined or saturated |
| `status` | string | `ok`, `undefined` (no comparable site) or `saturated` |
| `variance` | number | Only with `variance: true` and a finite distance |
| `comparableSites` | integer | Only with `variance: true` |

## Errors

| Code | Message |
|------|---------|
| 1001 | First sequence cannot be null |
| 1002 | Second sequence cannot be null |
| 1003 | Sequences must have the same length |
| 1004 | Unknown distance method |
| 1005 | Invalid gamma shape, or a method without a gamma correction / variance estimator |

## Example

**User Prompt:**
> Jukes-Cantor distance between `ACGTACGT` and `TCGTACGT`?

**Tool Call:**
```json
{ "tool": "pairwise_distance", "arguments": { "seq1": "ACGTACGT", "seq2": "TCGTACGT", "method": "JukesCantor" } }
```

**Response:**
```json
{ "distance": 0.13674, "status": "ok" }
```

One difference in 8 sites gives `p = 1/8`; the JC69 correction `-3/4·ln(5/6) ≈ 0.13674`.

`AAAA` vs `CCCC` under JC69 returns `{ "distance": null, "status": "saturated" }`; `----` vs `NNNN` returns `{ "distance": null, "status": "undefined" }`.

## References

- Jukes & Cantor (1969); Kimura (1980).
- [PhylogeneticAnalyzer.CalculatePairwiseDistance](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs#L223)

## See Also

- [distance_matrix](distance_matrix.md)
