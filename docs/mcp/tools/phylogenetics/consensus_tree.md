# consensus_tree

Strict, majority-rule (p) or extended majority-rule consensus of a set of trees.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Phylogenetics |
| **Tool Name** | `consensus_tree` |
| **Method ID** | `PhylogeneticAnalyzer.ConsensusTree` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Consensus tree of trees on the same taxa. method Strict (clades in every tree), MajorityRule (default; more than half of the trees for p = 0.5, else at least p, as ape consensus) or ExtendedMajorityRule (majority clades, then others by decreasing frequency while compatible, as PHYLIP CONSENSE MRe; equal frequencies are taken in clade-key order, which other programs may resolve differently). rooted=false (default) compares splits and roots the result next to the first leaf of the first tree; rooted=true compares clades. Returns the Newick with internal nodes labelled by frequency (no branch lengths) and the frequency of each non-trivial clade.

## Core Documentation Reference

- Source: [PhylogeneticAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `trees` | string[] | Yes | Trees in Newick format (at least one), same leaf names. |
| `method` | string | No | Strict | MajorityRule | ExtendedMajorityRule. Default: MajorityRule. |
| `p` | number | No | Threshold proportion in [0.5, 1], MajorityRule only. Default: 0.5. |
| `rooted` | boolean | No | Compare clades of rooted trees instead of splits. Default: false. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `newick` | string | Consensus tree; internal nodes labelled with their frequency, no branch lengths. |
| `clades` | object[] | Frequency of each non-trivial clade (clade, support). |

## Errors

| Code | Message |
|------|---------|
| 2001 | At least 1 tree required. |
| 2002 | Different leaf sets or a repeated leaf name. |
| 2003 | Unknown consensus method; p outside [0.5, 1]; p given for a method other than MajorityRule. |

## Examples

### Rooted majority rule

**Tool Call:**
```json
{"tool":"consensus_tree","arguments":{"trees":["(((A,B),C),(D,(E,F)));","(((A,B),C),(D,(E,F)));","(((A,B),D),(C,(E,F)));","((A,C),B,(D,(E,F)));","((A,E),(B,C),(D,F));"],"rooted":true}}
```

**Response:**
```json
{"newick":"((A,B)0.6,C,(D,(E,F)0.8)0.6);","clades":[{"clade":"E|F","support":0.8},{"clade":"A|B","support":0.6},{"clade":"D|E|F","support":0.6}]}
```

EF is in 4 of 5 trees, AB and DEF in 3 (ape `consensus(p = 0.5, rooted = TRUE)`); the 0.4 clades are dropped. Unrooted (default) keys name the side of each split without the first leaf of the first tree.

## See Also

- [bootstrap_support](bootstrap_support.md)
- [robinson_foulds_distance](robinson_foulds_distance.md)
