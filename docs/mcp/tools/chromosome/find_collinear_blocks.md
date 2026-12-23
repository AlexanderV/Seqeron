# find_collinear_blocks

MCScanX collinear blocks between two genomes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_collinear_blocks` |
| **Method ID** | `ChromosomeAnalyzer.FindCollinearBlocks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The algorithm and default cutoffs of MCScanX `-b 2` (Wang et al. 2012, Nucleic Acids Res 40:e49): chains of homologous gene pairs with the best
score = pairs x `matchScore` + intervening genes x `gapPenalty`. A block needs at least the score of `matchSize` pairs and an E-value below
`maxEValue`. Gaps are counted in genes, so pass all annotated genes in `species1Genes` and `species2Genes`; otherwise only genes with a pair count.

`find_synteny_blocks` takes a cutoff in Mb and a number of pairs instead, and gives the blocks for `detect_rearrangements`.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.Synteny.cs#L95](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Synteny.cs#L95)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `orthologPairs` | object[] | Yes | `{ chr1, start1, end1, gene1, chr2, start2, end2, gene2 }` of every homologous pair. |
| `species1Genes` | object[] | No | `{ chromosome, start, gene }` of all genes of the first genome. |
| `species2Genes` | object[] | No | `{ chromosome, start, gene }` of all genes of the second genome. |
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
| 1001 | orthologPairs is null |
| 1002 | A gene ends before it starts |
| 1003 | A score, cutoff or window is out of range |

## Example

Six collinear genes:

```json
{
  "orthologPairs": [
    {"chr1": "1", "start1": 0, "end1": 500, "gene1": "a0", "chr2": "2", "start2": 0, "end2": 500, "gene2": "b0"},
    {"chr1": "1", "start1": 1000, "end1": 1500, "gene1": "a1", "chr2": "2", "start2": 1000, "end2": 1500, "gene2": "b1"},
    {"chr1": "1", "start1": 2000, "end1": 2500, "gene1": "a2", "chr2": "2", "start2": 2000, "end2": 2500, "gene2": "b2"},
    {"chr1": "1", "start1": 3000, "end1": 3500, "gene1": "a3", "chr2": "2", "start2": 3000, "end2": 3500, "gene2": "b3"},
    {"chr1": "1", "start1": 4000, "end1": 4500, "gene1": "a4", "chr2": "2", "start2": 4000, "end2": 4500, "gene2": "b4"},
    {"chr1": "1", "start1": 5000, "end1": 5500, "gene1": "a5", "chr2": "2", "start2": 5000, "end2": 5500, "gene2": "b5"}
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
        "strand": "+",
        "geneCount": 6,
        "sequenceIdentity": "NaN"
      },
      "score": 300,
      "eValue": 0.00014745599999999907,
      "genePairs": [
        {"gene1": "a0", "gene2": "b0"},
        {"gene1": "a1", "gene2": "b1"},
        {"gene1": "a2", "gene2": "b2"},
        {"gene1": "a3", "gene2": "b3"},
        {"gene1": "a4", "gene2": "b4"},
        {"gene1": "a5", "gene2": "b5"}
      ]
    }
  ]
}
```

Six pairs score 300. Two genomes of six genes give an E-value far above that of a real annotation, hence `maxEValue`.

## References

- [ChromosomeAnalyzer.FindCollinearBlocks](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Synteny.cs#L95)
- [Synteny_Analysis.md](../../../algorithms/Chromosome_Analysis/Synteny_Analysis.md)
