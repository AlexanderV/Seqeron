# align_collinear_blocks

Multiple alignment of collinear blocks against every chromosome.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `align_collinear_blocks` |
| **Method ID** | `ChromosomeAnalyzer.AlignCollinearBlocks` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The progressive multiple alignment of MCScanX (the content of its HTML files): both segments of every block are laid beside the genes they cover,
each in the first free column. `depth` counts the blocks that contain a gene, its duplication depth.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.MultipleCollinearity.cs#L39](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.MultipleCollinearity.cs#L39)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `blocks` | object[] | Yes | `{ block, score, eValue, genePairs }`: items of `find_collinear_blocks` or `find_collinear_blocks_within_genome`, or of both. |
| `genes` | object[] | Yes | `{ chromosome, start, gene }` of all genes of the genomes. Names must be unique. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] | `{ chromosome, start, gene, columns, depth }`, one row per gene. `columns`: `{ block, partner }` or `null` for an empty column; `block` is the index of the block, `partner` the gene of the other segment, absent when the block has no pair for the gene. |

## Errors

| Code | Message |
|------|---------|
| 1001 | blocks or genes is null |
| 1002 | A gene name occurs twice, or a gene of the blocks is missing |

## Example

One block of two pairs around another gene:

```json
{
  "blocks": [
    {
      "block": {
        "species1Chromosome": "1",
        "species1Start": 0,
        "species1End": 2500,
        "species2Chromosome": "2",
        "species2Start": 0,
        "species2End": 1500,
        "strand": "+",
        "geneCount": 2,
        "sequenceIdentity": "NaN"
      },
      "score": 99,
      "eValue": 0,
      "genePairs": [{"gene1": "a0", "gene2": "b0"}, {"gene1": "a2", "gene2": "b1"}]
    }
  ],
  "genes": [
    {"chromosome": "1", "start": 0, "gene": "a0"},
    {"chromosome": "1", "start": 1000, "gene": "a1"},
    {"chromosome": "1", "start": 2000, "gene": "a2"},
    {"chromosome": "2", "start": 0, "gene": "b0"},
    {"chromosome": "2", "start": 1000, "gene": "b1"}
  ]
}
```

**Response:**
```json
{
  "items": [
    {"chromosome": "1", "start": 0, "gene": "a0", "columns": [{"block": 0, "partner": "b0"}], "depth": 1},
    {"chromosome": "1", "start": 1000, "gene": "a1", "columns": [{"block": 0}], "depth": 1},
    {"chromosome": "1", "start": 2000, "gene": "a2", "columns": [{"block": 0, "partner": "b1"}], "depth": 1},
    {"chromosome": "2", "start": 0, "gene": "b0", "columns": [{"block": 0, "partner": "a0"}], "depth": 1},
    {"chromosome": "2", "start": 1000, "gene": "b1", "columns": [{"block": 0, "partner": "a2"}], "depth": 1}
  ]
}
```

`a1` lies inside the block but has no partner.

## References

- [ChromosomeAnalyzer.AlignCollinearBlocks](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.MultipleCollinearity.cs#L39)
- [Synteny_Analysis.md](../../../algorithms/Chromosome_Analysis/Synteny_Analysis.md)
