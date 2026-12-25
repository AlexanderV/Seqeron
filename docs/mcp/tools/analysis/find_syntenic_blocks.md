# find_syntenic_blocks

Collinear runs of orthologous genes (syntenic blocks).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_syntenic_blocks` |
| **Method ID** | `ComparativeGenomics.FindSyntenicBlocks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds **syntenic (collinear) blocks** between two genomes with the MCScanX algorithm (Wang et al. 2012),
given an ortholog map (`genome1 gene id → genome2 gene id`): local repeat matches are collapsed, anchors are
chained by dynamic programming in both orientations (50 per pair, −1 per intervening gene, at most `maxGap`
intervening genes), chains scoring ≥ 50×`minBlockSize` are kept if their collinearity E-value is below
`maxEValue`. `genomeId` names the chromosome; genes are ordered by `start`, and real coordinates are required
by the E-value. With the defaults an isolated, perfectly collinear run needs 7 gene pairs (E = 4.6e-6).

For duplicated segments inside one genome (MCScanX `-b 1`) use `find_collinear_blocks_within_genome`
(Chromosome server).

Anchors are `orthologMap` or the many-to-many `anchorPairs` (`{ gene1Id, gene2Id }`), not both. `includeVisualization` adds a one-line-per-block text rendering (`ComparativeGenomics.VisualizeSynteny`).

## Core Documentation Reference

- Source: [ComparativeGenomics.cs#L192](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs#L192)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome1Genes` | object[] | Yes | Genes of genome 1. |
| `genome2Genes` | object[] | Yes | Genes of genome 2. |
| `orthologMap` | object | No | Mapping from genome1 gene id to genome2 gene id (omit when anchorPairs is given). |
| `minBlockSize` | integer | No | MCScanX MATCH_SIZE: chain-score cutoff is 50 × this (default 5). |
| `maxGap` | integer | No | MCScanX MAX_GAPS: maximum intervening genes between anchors (default 25). |
| `maxEValue` | number | No | MCScanX E_VALUE: keep blocks with E-value below this (default 1e-5). |
| `anchorPairs` | object[] | No | Many-to-many anchors (gene1Id, gene2Id); a gene may occur in several pairs, unknown ids are ignored. Give this or orthologMap. |
| `overlapWindow` | integer | No | MCScanX OVERLAP_WINDOW: matches sharing a gene within this many genes are collapsed to one anchor (default 5). |
| `includeVisualization` | boolean | No | Also return a one-line-per-block text rendering (default false). |

A Gene is `{ id, genomeId, start, end, strand, sequence? }`.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | Blocks `{ genome1Id, start1, end1, genome2Id, start2, end2, isInverted, geneCount, identity, score, eValue }` (`identity` is null: an ortholog map carries no identities) |
| `visualization` | string or null | Text rendering; null unless requested |

## Errors

None (empty inputs yield an empty result).

## Examples

### Example 1: Seven collinear anchors

**User Prompt:**
> Find syntenic blocks for 7 genes g0..g6 mapping 1:1 to h0..h6 in the same order.

**Expected Tool Call:**
```json
{
  "tool": "find_syntenic_blocks",
  "arguments": { "genome1Genes": "g0..g6 at 0,100,…", "genome2Genes": "h0..h6 at 0,100,…", "orthologMap": { "g0": "h0", "g1": "h1", "g2": "h2", "g3": "h3", "g4": "h4", "g5": "h5", "g6": "h6" } }
}
```

**Response:**
```json
{ "items": [ { "geneCount": 7, "isInverted": false, "score": 350, "eValue": 4.6e-06 } ] }
```
Seven adjacent collinear anchors form one forward block (MCScanX reports the same score and E-value; five or six are not significant).

## Performance

- **Time Complexity:** O(a log a + a·w) per DP pass for a anchors, w = anchors within `maxGap` genes (worst case O(a²)).
- **Space Complexity:** O(number of anchors).

## See Also

- [find_orthologs](find_orthologs.md)
- `find_collinear_blocks_within_genome` (Chromosome server) — duplicated segments inside one genome
- [detect_rearrangements](detect_rearrangements.md)
- [reversal_distance](reversal_distance.md)
