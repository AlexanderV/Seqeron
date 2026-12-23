# unrooted_robinson_foulds_distance

Unrooted Robinson-Foulds distance (bipartitions) and its normalized value RF / (2n - 6).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Phylogenetics |
| **Tool Name** | `unrooted_robinson_foulds_distance` |
| **Method ID** | `PhylogeneticAnalyzer.CalculateUnrootedRobinsonFoulds` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Root placement is ignored; only splits with at least two leaves on each side are compared (as ape `dist.topo` on unrooted trees, phangorn `RF.dist`). `normalizedDistance` is `RF / (2n - 6)` for `n` leaves (in [0, 1] for binary trees; 0 for `n = 3`, where only one topology exists). For rooted clade comparison use `robinson_foulds_distance`.

## Core Documentation Reference

- Source: [PhylogeneticAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `tree1` | string | Yes | First tree in Newick format. |
| `tree2` | string | Yes | Second tree in Newick format. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `distance` | integer |  |
| `normalizedDistance` | number |  |

## Errors

| Code | Message |
|------|---------|
| 2001 | Unrooted Robinson–Foulds distance requires at least 3 leaves per tree (no non-trivial bipartition exists below that). |
| 2002 | Different leaf sets or a repeated leaf name. |

## Examples

### No shared split among five taxa

**Tool Call:**
```json
{"tool": "unrooted_robinson_foulds_distance", "arguments": {"tree1": "((A,B),(C,D),E);", "tree2": "((A,C),(B,D),E);"}}
```

**Response:**
```json
{"distance": 4, "normalizedDistance": 1.0}
```

Neither split of the first tree occurs in the second: 4 / (2*5 - 6) = 1.

## See Also

- [robinson_foulds_distance](robinson_foulds_distance.md)
- [transfer_bootstrap_support](transfer_bootstrap_support.md)
