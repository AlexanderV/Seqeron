# transfer_bootstrap_support

Transfer bootstrap expectation (Lemoine et al. 2018) of a reference tree from supplied replicate trees.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Phylogenetics |
| **Tool Name** | `transfer_bootstrap_support` |
| **Method ID** | `PhylogeneticAnalyzer.TransferBootstrapSupport` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

For a reference split with `p` taxa on its smaller side, `phi` is the minimum number of taxa to move to turn it into a split of the replicate tree (leaf splits included, so `phi <= p - 1`); support is `1 - mean(phi)/(p - 1)` (as `booster -a tbe`). Trees are read as unrooted; splits with `p < 2` get no value. `bootstrap_support` generates the replicates itself from an alignment.

## Core Documentation Reference

- Source: [PhylogeneticAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `referenceTree` | string | Yes | Reference tree in Newick format. |
| `replicateTrees` | string[] | Yes | Replicate trees (at least one) with the same leaf names. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] |  |

## Errors

| Code | Message |
|------|---------|
| 2001 | At least 1 replicate tree required. |
| 2002 | Different leaf sets or a repeated leaf name. |

## Examples

### One replicate identical, one regrouped

**Tool Call:**
```json
{"tool": "transfer_bootstrap_support", "arguments": {"referenceTree": "((A,B),(C,D),(E,F));", "replicateTrees": ["((A,B),(C,D),(E,F));", "((A,C),(B,D),(E,F));"]}}
```

**Response:**
```json
{"items":[{"clade":"A|B","support":0.5},{"clade":"C|D","support":0.5},{"clade":"E|F","support":1}]}
```

Splits AB and CD are one taxon move away in the second replicate (support 0.5); EF is present in both (support 1).

## See Also

- [bootstrap_support](bootstrap_support.md)
- [unrooted_robinson_foulds_distance](unrooted_robinson_foulds_distance.md)
