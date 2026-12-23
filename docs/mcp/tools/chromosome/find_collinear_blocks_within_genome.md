# find_collinear_blocks_within_genome

MCScanX collinear blocks within one genome (duplicated segments).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_collinear_blocks_within_genome` |
| **Method ID** | `ChromosomeAnalyzer.FindCollinearBlocksWithinGenome` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

As `find_collinear_blocks`, among homologous gene pairs of the same genome (MCScanX `-b 1`): segmental and whole-genome duplications. The pairs may be in any order and
in both directions. A segment paired with itself, such as a tandem array, is not a block; use `find_tandem_pairs` for those.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.Synteny.cs#L125](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Synteny.cs#L125)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `paralogPairs` | object[] | Yes | `{ chr1, start1, end1, gene1, chr2, start2, end2, gene2 }` of every homologous pair of the genome. |
| `genes` | object[] | No | `{ chromosome, start, gene }` of all genes of the genome. |
| `matchScore` | integer | No | Score of a gene pair (`-k`, default 50). |
| `matchSize` | integer | No | Score cutoff in gene pairs (`-s`, default 5). |
| `gapPenalty` | integer | No | Score of one intervening gene (`-g`, default -1). |
| `maxGaps` | integer | No | Most intervening genes between neighbouring pairs (`-m`, default 25). |
| `maxEValue` | number | No | Blocks with an E-value of at least this are dropped (`-e`, default 1e-5). |
| `overlapWindow` | integer | No | Matches of a gene to partners at most this many genes apart are collapsed (`-w`, default 5). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] | `{ block, score, eValue, genePairs }`. `block`: `{ species1Chromosome, species1Start, species1End, species2Chromosome, species2Start, species2End, strand, geneCount, sequenceIdentity }` (`sequenceIdentity` is `"NaN"`); `genePairs`: `{ gene1, gene2 }` in the order of the first segment. |

## Errors

| Code | Message |
|------|---------|
| 1001 | paralogPairs is null |
| 1002 | A gene ends before it starts |
| 1003 | A score, cutoff or window is out of range |

## Example

Inverted copy on another chromosome:

```json
{
  "paralogPairs": [
    {"chr1": "1", "start1": 0, "end1": 500, "gene1": "a0", "chr2": "2", "start2": 5000, "end2": 5500, "gene2": "b5"},
    {"chr1": "1", "start1": 1000, "end1": 1500, "gene1": "a1", "chr2": "2", "start2": 4000, "end2": 4500, "gene2": "b4"},
    {"chr1": "1", "start1": 2000, "end1": 2500, "gene1": "a2", "chr2": "2", "start2": 3000, "end2": 3500, "gene2": "b3"},
    {"chr1": "1", "start1": 3000, "end1": 3500, "gene1": "a3", "chr2": "2", "start2": 2000, "end2": 2500, "gene2": "b2"},
    {"chr1": "1", "start1": 4000, "end1": 4500, "gene1": "a4", "chr2": "2", "start2": 1000, "end2": 1500, "gene2": "b1"},
    {"chr1": "1", "start1": 5000, "end1": 5500, "gene1": "a5", "chr2": "2", "start2": 0, "end2": 500, "gene2": "b0"}
  ],
  "maxEValue": 1
}
```

**Response:**
```json
{
  "items": [
    {
      "block": {
        "species1Chromosome": "1",
        "species1Start": 0,
        "species1End": 5500,
        "species2Chromosome": "2",
        "species2Start": 0,
        "species2End": 5500,
        "strand": "-",
        "geneCount": 6,
        "sequenceIdentity": "NaN"
      },
      "score": 300,
      "eValue": 0.00014745599999999907,
      "genePairs": [
        {"gene1": "a0", "gene2": "b5"},
        {"gene1": "a1", "gene2": "b4"},
        {"gene1": "a2", "gene2": "b3"},
        {"gene1": "a3", "gene2": "b2"},
        {"gene1": "a4", "gene2": "b1"},
        {"gene1": "a5", "gene2": "b0"}
      ]
    }
  ]
}
```

## References

- [ChromosomeAnalyzer.FindCollinearBlocksWithinGenome](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Synteny.cs#L125)
- [Synteny_Analysis.md](../../../algorithms/Chromosome_Analysis/Synteny_Analysis.md)
