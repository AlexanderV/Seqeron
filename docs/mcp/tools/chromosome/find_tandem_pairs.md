# find_tandem_pairs

Homologous gene pairs that are direct neighbours on a chromosome.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_tandem_pairs` |
| **Method ID** | `ChromosomeAnalyzer.FindTandemPairs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Tandem duplicates as in the `.tandem` file of MCScanX: homologous genes with no gene between them, each pair once (also when it is given in both orders). Give all annotated genes, since a missing one makes
others look adjacent.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.MultipleCollinearity.cs#L73](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.MultipleCollinearity.cs#L73)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `homologousPairs` | object[] | Yes | `{ gene1, gene2 }` of every homologous pair. |
| `genes` | object[] | Yes | `{ chromosome, start, gene }` of all genes. Names must be unique. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] | `{ gene1, gene2 }` as given, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | homologousPairs or genes is null |
| 1002 | A gene name occurs twice, or a gene of a pair is missing |

## Example

Neighbours and genes apart:

```json
{
  "homologousPairs": [{"gene1": "a0", "gene2": "a1"}, {"gene1": "a0", "gene2": "a2"}],
  "genes": [
    {"chromosome": "1", "start": 0, "gene": "a0"},
    {"chromosome": "1", "start": 1000, "gene": "a1"},
    {"chromosome": "1", "start": 2000, "gene": "a2"}
  ]
}
```

**Response:**
```json
{"items": [{"gene1": "a0", "gene2": "a1"}]}
```

## References

- [ChromosomeAnalyzer.FindTandemPairs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.MultipleCollinearity.cs#L73)
- [Synteny_Analysis.md](../../../algorithms/Chromosome_Analysis/Synteny_Analysis.md)
