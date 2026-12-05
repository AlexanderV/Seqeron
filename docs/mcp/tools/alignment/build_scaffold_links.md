# build_scaffold_links

Scaffolding links from read pairs aligned to contig ends, with the link counting and filters of SSPACE-Basic v2.0 (Boetzer, Henkel, Jansen, Butler & Pirovano 2011, Bioinformatics 27:578).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `build_scaffold_links` |
| **Method ID** | `SequenceAssembler.BuildScaffoldLinks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Scaffolding links from read pairs aligned to contig ends. A pair on two contigs is placed on the contig ends by the strands of its mates and the library orientation (FR, RF, FF, RR); its distance is `d = insert - ((len(A) - start(A)) + start(B))` (start = outer end of the read) and it is used only when `d >= -insertSizeError * insert`. Pairs are bundled per contig-end pair (the mirror adjacency is counted too). Repeat/branch filter (`determineRepeats`): an end whose two best partners (>= `minLinks` links each) are not linked to each other loses all its links when the ratio of their link counts or of their links per available space is >= `maxLinkRatio` (or the two disagree on the best partner); otherwise only the best partner is kept; two partners linked to each other are chained. The chains of the SSPACE layout (`computeLayout`) are returned as links: `weight` = number of pairs, `gapSize` = mean distance truncated toward zero (or the GapEst ML estimate with `maximumLikelihoodGaps`), ready for `scaffold_contigs`. Pairs on one contig and on contigs shorter than `minContigLength` are ignored; with `read1`/`read2` given, duplicate pairs (also as reverse complement) count once. Ties that SSPACE leaves to Perl hash order are broken by contig index.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1732](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs#L1732)
- Algorithm: [Scaffolding](../../../algorithms/Extended_Assembly/Scaffolding.md) (section 5.7)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigLengths` | array<integer> | Yes | Contig lengths (each >= 1). |
| `placements` | array<object> | Yes | Aligned read pairs {contig1, start1 (0-based leftmost), length1, reverse1, contig2, start2, length2, reverse2, read1?, read2?}; mate 1 = first mate of the library orientation. |
| `insertMean` | number | Yes | Library insert size (SSPACE insert_size, > 0). |
| `insertStdDev` | number | Yes | Insert size standard deviation (>= 0; > 0 unless insertSizeError is given and the optional outputs are off). |
| `minLinks` | integer | No | SSPACE -k: minimum number of links (>= 1, default 5). (default: 5) |
| `maxLinkRatio` | number | No | SSPACE -a: maximum link ratio in [0, 1] (default 0.7). |
| `orientation` | string | No | Library orientation FR (default), RF, FF or RR (mate 1 then mate 2). |
| `minContigLength` | integer | No | SSPACE -z: contigs shorter than this are not scaffolded (default 0). |
| `insertSizeError` | number | No | SSPACE insert size error fraction: pairs with distance below -error*insert are rejected (default insertStdDev/insertMean). |
| `maximumLikelihoodGaps` | boolean | No | Use the GapEst maximum-likelihood gap (estimate_gap_size) instead of the truncated mean distance (default false). |
| `reportStdDev` | boolean | No | Report stdDev = insertStdDev/sqrt(links) on each link (default false = 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `links` | array<object> | Links `{contig1, contig2, gapSize, contig1Reversed, contig2Reversed, weight, stdDev}` of the chains, in seed order; the input format of `scaffold_contigs`. |

## Errors

| Code | Message |
|------|---------|
| — | ArgumentException: contigLengths or placements is null, orientation not FR/RF/FF/RR |
| — | ArgumentOutOfRangeException: insertMean <= 0, insertStdDev < 0, minLinks < 1, maxLinkRatio outside [0, 1], contig length < 1, a placement outside its contig |

## Examples

### Example 1

Six FR pairs from the end of contig 0 to the start of contig 1, each at distance 100 (insert 300):

**Tool Call:**
```json
{
  "tool": "build_scaffold_links",
  "arguments": {
    "contigLengths": [1000, 1000],
    "placements": [
      {"contig1": 0, "start1": 900, "length1": 50, "reverse1": false, "contig2": 1, "start2": 50, "length2": 50, "reverse2": true},
      {"contig1": 0, "start1": 900, "length1": 50, "reverse1": false, "contig2": 1, "start2": 50, "length2": 50, "reverse2": true},
      {"contig1": 0, "start1": 900, "length1": 50, "reverse1": false, "contig2": 1, "start2": 50, "length2": 50, "reverse2": true},
      {"contig1": 0, "start1": 900, "length1": 50, "reverse1": false, "contig2": 1, "start2": 50, "length2": 50, "reverse2": true},
      {"contig1": 0, "start1": 900, "length1": 50, "reverse1": false, "contig2": 1, "start2": 50, "length2": 50, "reverse2": true},
      {"contig1": 0, "start1": 900, "length1": 50, "reverse1": false, "contig2": 1, "start2": 50, "length2": 50, "reverse2": true}
    ],
    "insertMean": 300,
    "insertStdDev": 30,
    "insertSizeError": 0.25
  }
}
```

**Response:**
```json
{
  "links": [
    {"contig1": 0, "contig2": 1, "gapSize": 100, "contig1Reversed": false, "contig2Reversed": false, "weight": 6, "stdDev": 0}
  ]
}
```
