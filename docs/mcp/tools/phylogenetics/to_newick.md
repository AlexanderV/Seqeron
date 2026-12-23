# to_newick

Serialize a phylogenetic tree to canonical Newick format.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Phylogenetics |
| **Tool Name** | `to_newick` |
| **Method ID** | `PhylogeneticAnalyzer.ToNewick` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Accepts a Newick string, parses it (see [parse_newick](parse_newick.md)), and re-emits canonical Newick. Branch lengths are written losslessly (shortest invariant-culture form that parses back to the same number) when `includeBranchLengths` is true, including a non-zero root length, and omitted otherwise. Leaf and internal labels containing whitespace, `( ) [ ] ' : ; ,` or `_` are single-quoted (`'` doubled), so names survive a round-trip; `[comments]` are dropped.

## Core Documentation Reference

- Source: [PhylogeneticAnalyzer.cs#L622](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs#L622)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `newick` | string | Yes | Input tree in Newick format (min length 1) |
| `includeBranchLengths` | boolean | No | Whether to include branch lengths (default `true`) |
| `convertUnderscores` | boolean | No | Read underscores in unquoted labels as blanks (PHYLIP convention). Default `false` (kept, as Biopython) |

## Returns

| Field | Type | Description |
|-------|------|-------------|
| `newick` | string | Canonical Newick serialization |

## Errors

| Code | Message |
|------|---------|
| 2001 | Newick string is empty |
| 2002 | Malformed Newick string |

## Example

**User Prompt:**
> Normalize `(A:0.1,B:0.2,C:0.3)` to canonical Newick.

**Tool Call:**
```json
{ "tool": "to_newick", "arguments": { "newick": "(A:0.1,B:0.2,C:0.3);", "includeBranchLengths": true } }
```

**Response:**
```json
{ "newick": "(A:0.1,B:0.2,C:0.3);" }
```

Branch lengths are re-emitted without loss of precision. With `includeBranchLengths = false` the same input yields `(A,B,C);`.

## References

- Olsen (1990); Wikipedia: Newick format.
- [PhylogeneticAnalyzer.ToNewick](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs#L622)

## See Also

- [parse_newick](parse_newick.md)
- [build_phylogenetic_tree](build_phylogenetic_tree.md)
