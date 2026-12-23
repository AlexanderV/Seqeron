# node_depths

Depth (distance from the root) of every node of a tree.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Phylogenetics |
| **Tool Name** | `node_depths` |
| **Method ID** | `PhylogeneticAnalyzer.GetNodeDepths` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Depth of every node, as Biopython Bio.Phylo depths(): the root has its own branch length (usually 0), every other node adds its branch length to its parent's depth, or 1 per branch with unitBranchLengths=true. Nodes are in preorder with the parent's index (-1 for the root). depth is null if the sum exceeds the double range.

## Core Documentation Reference

- Source: [PhylogeneticAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `newick` | string | Yes | Tree in Newick format. |
| `unitBranchLengths` | boolean | No | Count branches instead of adding branch lengths. Default: false. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `nodes` | object[] | Per node: index, parent (-1 for the root), name, isLeaf, depth. |

## Errors

| Code | Message |
|------|---------|
| 2001 | Invalid Newick string. |

## Examples

### Depths by branch length

**Tool Call:**
```json
{"tool":"node_depths","arguments":{"newick":"((A:1,B:2.5)X:0.5,(C:3,(D:1.25,E:0.75)Y:2)Z:1.5):0.25;"}}
```

**Response:**
```json
{"nodes":[{"index":0,"parent":-1,"name":"","isLeaf":false,"depth":0.25},{"index":1,"parent":0,"name":"X","isLeaf":false,"depth":0.75},{"index":2,"parent":1,"name":"A","isLeaf":true,"depth":1.75},{"index":3,"parent":1,"name":"B","isLeaf":true,"depth":3.25},{"index":4,"parent":0,"name":"Z","isLeaf":false,"depth":1.75},{"index":5,"parent":4,"name":"C","isLeaf":true,"depth":4.75},{"index":6,"parent":4,"name":"Y","isLeaf":false,"depth":3.75},{"index":7,"parent":6,"name":"D","isLeaf":true,"depth":5},{"index":8,"parent":6,"name":"E","isLeaf":true,"depth":4.5}]}
```

Identical to `Bio.Phylo` `Tree.depths()`; the root keeps its own length 0.25.

## See Also

- [tree_depth](tree_depth.md)
- [tree_length](tree_length.md)
- [patristic_distance](patristic_distance.md)
