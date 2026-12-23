# find_synteny_blocks

Identify collinear synteny blocks from ortholog gene pairs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_synteny_blocks` |
| **Method ID** | `ChromosomeAnalyzer.FindSyntenyBlocks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

For each pair of chromosomes, chains the ortholog pairs with the MCScanX dynamic programming (Wang et al.
2012; +50 per pair, −1 per intervening gene) and reports runs of at least `minGenes` pairs whose neighbours
are at most `maxGap` Mb apart, with strand (`+` same order, `-` reversed) and gene count. Single pairs out of
order do not break a block; another run of `minGenes` pairs in between does. There is no E-value filter: the
MCScanX cutoffs are available in C# as `ChromosomeAnalyzer.FindCollinearBlocks`.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.Synteny.cs#L46](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Synteny.cs#L46)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `orthologPairs` | array | Yes | `{ chr1, start1, end1, gene1, chr2, start2, end2, gene2 }`. |
| `minGenes` | integer | No | Minimum genes per block (default 3, ≥ 1; 1 acts as 2). |
| `maxGap` | integer | No | Max distance between neighbouring genes in Mb, in either genome (default 10, ≥ 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | Blocks with `species1Chromosome`, `species2Chromosome`, coordinates, `strand`, `geneCount`, `sequenceIdentity` (`"NaN"`: unknown from coordinates). |

## Errors

| Code | Message |
|------|---------|
| 1001 | Ortholog pairs cannot be null |
| 1002 | Minimum genes must be positive |
| 1003 | `maxGap` is negative |
| 1004 | A gene ends before it starts |

## Example

Five same-order `chr1`↔`chrA` orthologs → one forward block with `geneCount = 5`, `strand = "+"`.

## References

- [ChromosomeAnalyzer.FindSyntenyBlocks](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Synteny.cs#L46)
- [detect_rearrangements](detect_rearrangements.md)
