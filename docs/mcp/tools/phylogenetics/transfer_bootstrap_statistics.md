# transfer_bootstrap_statistics

Average transfer distance per branch and transfer index per taxon (booster auxiliary outputs).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Phylogenetics |
| **Tool Name** | `transfer_bootstrap_statistics` |
| **Method ID** | `PhylogeneticAnalyzer.TransferBootstrapStatistics` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Auxiliary outputs of transfer bootstrap (booster -a tbe): for each internal branch of the reference tree its depth p (taxa on the smaller side), average transfer distance over the replicate trees and TBE support; for each taxon the transfer index in percent (booster -S): how often it must be moved on branches with p >= ceil(1/distanceCutoff + 1) and normalised distance <= distanceCutoff. transferIndex is null when some replicate has no such branch (e.g. no branch with p >= 5 at the default 0.3). The two branches at a bifurcating root are listed separately, as booster.

## Core Documentation Reference

- Source: [PhylogeneticAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Phylogenetics/PhylogeneticAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `referenceTree` | string | Yes | Reference tree in Newick format. |
| `replicateTrees` | string[] | Yes | Replicate trees in Newick format (at least one), same leaf names as the reference. |
| `distanceCutoff` | number | No | Normalised transfer distance cutoff of the transfer index, in (0, 1] (booster -d). Default: 0.3. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `branches` | object[] | Per branch: clade, depth, averageTransferDistance, support. |
| `taxa` | object[] | Per taxon: taxon, transferIndex (percent; null where undefined). |

## Errors

| Code | Message |
|------|---------|
| 2001 | At least 1 replicate tree required. |
| 2002 | Different leaf sets or a repeated leaf name. |
| 2003 | distanceCutoff outside (0, 1]. |

## Examples

### Transfer index at cutoff 0.5

**Tool Call:**
```json
{"tool":"transfer_bootstrap_statistics","arguments":{"referenceTree":"(t3,(t0,t4),(((t6,t7),t2),(t1,(t5,t8))));","replicateTrees":["(t8,(t0,t7),(((t3,t4),t2),(t6,(t5,t1))));","(t5,(t0,t3),(((t7,t6),t2),(t8,(t4,t1))));","(t0,(t6,t4),(((t2,t7),t5),(t1,(t3,t8))));"],"distanceCutoff":0.5}}
```

**Response:**
```json
{"branches":[{"clade":"t0|t4","depth":2,"averageTransferDistance":1,"support":0},{"clade":"t1|t2|t5|t6|t7|t8","depth":3,"averageTransferDistance":1.333333,"support":0.333333},{"clade":"t2|t6|t7","depth":3,"averageTransferDistance":1,"support":0.5},{"clade":"t1|t5|t8","depth":3,"averageTransferDistance":1.666667,"support":0.166667},{"clade":"t6|t7","depth":2,"averageTransferDistance":0.666667,"support":0.333333},{"clade":"t5|t8","depth":2,"averageTransferDistance":1,"support":0}],"taxa":[{"taxon":"t3","transferIndex":0},{"taxon":"t0","transferIndex":16.666667},{"taxon":"t4","transferIndex":16.666667},{"taxon":"t6","transferIndex":33.333333},{"taxon":"t7","transferIndex":0},{"taxon":"t2","transferIndex":0},{"taxon":"t1","transferIndex":0},{"taxon":"t5","transferIndex":0},{"taxon":"t8","transferIndex":16.666667}]}
```

Branches are those of the reference with at least 2 taxa on each side; booster `-S -d 0.5` prints the same MeanMinDist and tIndex (t6 moves on 1/3 of the close branches, 33.33 %). With the default cutoff 0.3 only branches with p >= 5 count, so on 9 taxa the index is null.

## See Also

- [transfer_bootstrap_support](transfer_bootstrap_support.md)
- [bootstrap_support](bootstrap_support.md)
