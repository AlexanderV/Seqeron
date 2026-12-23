# analyze_centromere

Locate the centromere region of a chromosome sequence and classify its type.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `analyze_centromere` |
| **Method ID** | `ChromosomeAnalyzer.AnalyzeCentromere` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Predicts the centromere from the sequence alone. Tandem repeats with a monomer of 100-200 bp are clustered into families, and
the largest region of the most abundant family is reported (Melters et al. 2013; limits of quarTeT CentroMiner). The class
follows from the arm ratio (q/p) about the midpoint of the region, per Levan et al. (1964):

| Arm ratio (q/p) | Type |
|-----------------|------|
| p = 0 | Telocentric |
| ≤ 1.7 | Metacentric |
| 1.7 – 3.0 | Submetacentric |
| 3.0 – 7.0 | Subtelocentric |
| ≥ 7.0 | Acrocentric |

Without such a region the type is `Unknown` and `start`/`end` are null. This also holds for homopolymers and microsatellites.
The position of a functional centromere is set by CENP-A chromatin, so the result is a prediction. The search takes minutes
for tens of megabases.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.Centromere.cs#L135](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Centromere.cs#L135)
- Reference: Melters DP et al. (2013). *Genome Biology* 14:R10. Lin Y et al. (2023). *Horticulture Research* 10:uhad127.
- Reference: Levan A, Fredga K, Sandberg AA (1964). "Nomenclature for centromeric position on chromosomes." *Hereditas* 52(2):201–220.

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomeName` | string | Yes | Chromosome name (echoed in result). |
| `sequence` | string | Yes | Chromosome nucleotide sequence. |
| `windowSize` | integer | No | Shortest region reported, in bp (default 100000, must be > 0). Arrays up to half of it apart are joined. |
| `minAlphaSatelliteContent` | number | No | Minimum fraction of the region covered by the repeat, in [0, 1] (default 0.3). Applies to any satellite. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `chromosome` | string | Chromosome name echoed from input. |
| `start` | integer \| null | Centromere start (bp); null if not detected. |
| `end` | integer \| null | Centromere end (bp); null if not detected. |
| `length` | integer | Centromere length (bp) = end − start; 0 if not detected. |
| `centromereType` | string | Metacentric / Submetacentric / Subtelocentric / Acrocentric / Telocentric / Unknown. |
| `alphaSatelliteContent` | number | Fraction of the region covered by human alpha-satellite monomers, 0-1. |
| `tandemRepeatContent` | number | Fraction of the region covered by the candidate repeat, 0-1. |
| `monomerLength` | integer | Length of the candidate monomer in bp; 0 if not detected. |
| `isAcrocentric` | boolean | True when `centromereType` is Acrocentric. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Chromosome name cannot be null or empty |
| 1003 | Window size must be positive |
| 1004 | Minimum alpha-satellite content must be in [0, 1] |

## Examples

### Example 1: Alpha-satellite array

**User Prompt:**
> Find the centromere in this sequence: 100 copies of the alpha-satellite consensus between runs of N.

**Expected Tool Call:**
```json
{
  "tool": "analyze_centromere",
  "arguments": { "chromosomeName": "chr1", "sequence": "N…(2000)CATTCTCAG…(171 bp × 100)N…(30000)", "windowSize": 10000, "minAlphaSatelliteContent": 0.3 }
}
```

**Response:**
```json
{
  "chromosome": "chr1",
  "start": 2000,
  "end": 19100,
  "length": 17100,
  "centromereType": "Subtelocentric",
  "alphaSatelliteContent": 1.0,
  "isAcrocentric": false,
  "tandemRepeatContent": 1.0,
  "monomerLength": 171
}
```

### Example 2: Random non-repetitive sequence

**User Prompt:**
> Is there a centromere in this random 500 kb sequence?

**Response:**
```json
{
  "chromosome": "chr1",
  "start": null,
  "end": null,
  "length": 0,
  "centromereType": "Unknown",
  "alphaSatelliteContent": 0.0,
  "isAcrocentric": false,
  "tandemRepeatContent": 0.0,
  "monomerLength": 0
}
```

## References

- [ChromosomeAnalyzer.AnalyzeCentromere](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Centromere.cs#L135)
- Levan et al. (1964), *Hereditas* 52(2):201–220.
