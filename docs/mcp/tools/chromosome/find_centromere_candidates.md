# find_centromere_candidates

Rank candidate centromeric regions of a genome by the abundance of their tandem repeat.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_centromere_candidates` |
| **Method ID** | `ChromosomeAnalyzer.FindCentromereCandidates` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds tandem repeats with a monomer of `minPeriod` to `maxPeriod` bp, groups them into families of similar monomers, joins neighbouring arrays
of a family into regions, adds other copies of the family monomer in and next to them, and ranks the regions by the abundance of the family in the whole input: the most abundant tandem repeat of a genome is
the candidate centromeric repeat (Melters et al. 2013, Genome Biol 14:R10). The default limits are those of quarTeT CentroMiner. Needs no
reference sequence, so it works for any species. Give all chromosomes together. For one chromosome with its
centromere type use `analyze_centromere`.

Takes minutes for tens of megabases. See [Centromere_Analysis.md](../../../algorithms/Chromosome_Analysis/Centromere_Analysis.md).

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.Centromere.cs#L206](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Centromere.cs#L206)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomes` | object[] | Yes | `{ id, sequence }` of every chromosome. |
| `minPeriod` | integer | No | Shortest monomer in bp (default 100). |
| `maxPeriod` | integer | No | Longest monomer in bp (default 200). |
| `minMonomerIdentity` | number | No | Minimum identity of two monomers of a family (default 0.8). |
| `maxPeriodDifference` | integer | No | Largest length difference of two monomers of a family in bp (default 10). |
| `maxGap` | integer | No | Largest gap between two arrays of a region in bp (default 50,000). |
| `minRegionLength` | integer | No | Shortest region in bp (default 100,000). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | object[] | `{ chromosome, start, end, monomer, repeatLength, familyLength, length, repeatCoverage }`: 0-based, `end` exclusive; `repeatLength` bases of the region inside arrays and other copies of the monomer, `familyLength` bases inside arrays of the family in the whole input. |

## Errors

| Code | Message |
|------|---------|
| 1001 | chromosomes is null |
| 1002 | A limit is out of range |

## Example

Small limits:

```json
{
  "chromosomes": [
    {
      "id": "1",
      "sequence": "GATTACATTGCCAGTCCATGACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCACGTTGCAGGTCTTCAGGACTTAGCATCGGAT"
    }
  ],
  "minPeriod": 10,
  "maxPeriod": 20,
  "maxPeriodDifference": 1,
  "maxGap": 50,
  "minRegionLength": 100
}
```

**Response:**
```json
{
  "items": [
    {
      "chromosome": "1",
      "start": 20,
      "end": 260,
      "monomer": "ACGTTGCAGGTC",
      "repeatLength": 240,
      "familyLength": 240,
      "length": 240,
      "repeatCoverage": 1
    }
  ]
}
```

## References

- [ChromosomeAnalyzer.FindCentromereCandidates](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Centromere.cs#L206)
- [Centromere_Analysis.md](../../../algorithms/Chromosome_Analysis/Centromere_Analysis.md)
