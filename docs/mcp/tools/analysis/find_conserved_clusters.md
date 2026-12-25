# find_conserved_clusters

Find conserved gene clusters (common intervals) across genomes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_conserved_clusters` |
| **Method ID** | `ComparativeGenomics.FindConservedClusters` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds gene clusters conserved in **every** genome. Genes are mapped to ortholog groups via
`orthologGroups` (genes without a group are non-members); `genomeId` names the chromosome, and a
cluster never spans two chromosomes. Chromosomes listed in `circularChromosomes` are circular: a cluster may continue from
the last gene to the first (Heber & Stoye 2001, WABI; Béal et al. 2004 §5.2).

- `maxGap` = 0 (default): all **common intervals** — sets of groups that are exactly the content of a
  contiguous window in every genome (Uno & Yagiura 2000; Heber & Stoye 2001; Didier et al. 2013).
- `maxGap` > 0: **gene teams** (max-gap clusters; Béal et al. 2004; He & Goldwasser 2005) — the maximal
  sets whose members form, in every genome, a chain with at most `maxGap` other genes between neighbours.

Requires at least two genomes (otherwise empty). Results are sorted by size, then lexicographically.

## Core Documentation Reference

- Source: [ComparativeGenomics.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomes` | object[][] | Yes | One gene array per genome |
| `orthologGroups` | object | Yes | Map gene id → ortholog-group id |
| `minClusterSize` | integer | No | Minimum distinct groups per cluster (default 3, ≥ 2) |
| `maxGap` | integer | No | Other genes allowed between neighbouring members (default 0; > 0 → gene teams) |
| `circularChromosomes` | string[] | No | `genomeId` values that are circular chromosomes (default: all linear) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `clusters` | string[][] | Each cluster is a sorted list of ortholog-group ids |

## Errors

| Code | Message |
|------|---------|
| 1001 | At least one genome is required |
| 1001 | Ortholog groups map cannot be null |

## Examples

### Example 1: Two identical genomes

Genes A,B,C (groups g1,g2,g3) in the same order in both genomes, `minClusterSize` 2:

**Response:**
```json
{ "clusters": [ ["g1","g2"], ["g2","g3"], ["g1","g2","g3"] ] }
```

### Example 2: A single genome

One genome → **Response:** `{ "clusters": [] }` (a common interval requires ≥ 2 genomes).

## Performance

- **Common intervals:** O(g · n²) time plus output size over g genomes of n genes; O(n²) memory per genome.
- **Gene teams:** divide and conquer (He & Goldwasser 2005); O(n²) for two genomes.

## See Also

- [find_syntenic_blocks](find_syntenic_blocks.md)
- [find_orthologs](find_orthologs.md)
