# assess_spliced_protein_completeness

Assess assembly completeness with protein marker genes aligned with splicing (see find_spliced_protein_hits): each marker is classified with the compleasm rules (identity 0.4 protein default) into complete single-copy / duplicated / fragmented / missing; a gene with introns is one complete hit instead of several fragments. BUSCO percentages and C:S:D:F:M notation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `assess_spliced_protein_completeness` |
| **Method ID** | `GenomeAssemblyAnalyzer.AssessSplicedProteinCompleteness` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Assess assembly completeness with protein marker genes aligned with splicing (see find_spliced_protein_hits): each marker is classified with the compleasm rules (identity 0.4 protein default) into complete single-copy / duplicated / fragmented / missing; a gene with introns is one complete hit instead of several fragments. BUSCO percentages and C:S:D:F:M notation.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L529](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L529)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly` | array<object> | Yes | Assembled nucleotide sequences (id, sequence). |
| `markerProteins` | array<object> | Yes | Marker proteins (geneId, amino-acid sequence). |
| `identityThreshold` | number | No | Identity threshold in [0, 1] (compleasm min_identity; protein default 0.4). |
| `coverageThreshold` | number | No | Aligned-fraction threshold for a complete hit in [0, 1] (compleasm min_complete; default 0.9). |
| `minLengthFraction` | number | No | Aligned fraction that makes a hit valid regardless of identity, in [0, 1] (compleasm min_length_percent; default 0.6). |
| `minIntron` | integer | No | Minimum intron length (default 30; at least 4). |
| `maxIntron` | integer | No | Maximum intron length for window sizing (default 10000). |
| `seedMaxEValue` | number | No | E-value cut-off of the seed hits (> 0; default 1e-3). |
| `geneticCode` | integer | No | NCBI genetic code (translation table) number of the spliced codon scoring and seed translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `totalGenes` | integer | |
| `complete` | integer | |
| `completeSingleCopy` | integer | |
| `completeDuplicated` | integer | |
| `fragmented` | integer | |
| `missing` | integer | |
| `completenessPercent` | number | |
| `duplicationPercent` | number | |
| `buscoNotation` | string | |

## Errors

| Code | Message |
|------|---------|
| 1001 | Assembly cannot be null |
| 1002 | Marker proteins cannot be null |
| 1003 | Identity threshold must be in [0, 1] |
| 1004 | Coverage threshold must be in [0, 1] |
| 1005 | Minimum length fraction must be in [0, 1] |
| 1006 | Minimum intron length must be at least 4 |
| 1007 | Maximum intron length cannot be below the minimum |
| 1008 | Seed E-value cut-off must be positive |

## Examples

### Example 1: One spliced marker

**Tool Call:**
```json
{
  "tool": "assess_spliced_protein_completeness",
  "arguments": {
    "assembly": [
      {
        "id": "scaf",
        "sequence": "ACGTTGCAATGAAAACTGCTTATATTGCTAAACAGCGTCAGATTTCTTTTGTTAAATCTCATTTTTCTCGTCAGCTGGAAGAACGTCTGGGTCTGATTGAAGTTCAGGCTCCTATTCTGTCTCGTGTTGGTGATGGTACTCAGGATAATCTGTCTGGTGTAAGTATGCATGCATGCATTTCTCTTTCTCTTTCCAGGCTGAAAAAGCTGTTCAGGTTAAAGTTAAAGCTCTGCCTGATGCTCAGTTTGAAGTTGTTCATTCTCTGGCTAAATGGAAACGTCAGACTCTGGGTCAGCATGATTTTTCTGCTGGTGAAGGTCTGTATTTGACCAG"
      }
    ],
    "markerProteins": [
      {
        "id": "g",
        "sequence": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLY"
      }
    ]
  }
}
```

**Response:**
```json
{
  "totalGenes": 1,
  "complete": 1,
  "completeSingleCopy": 1,
  "completeDuplicated": 0,
  "fragmented": 0,
  "missing": 0,
  "completenessPercent": 100,
  "duplicationPercent": 0,
  "singleCopyPercent": 100,
  "fragmentedPercent": 0,
  "missingPercent": 0,
  "buscoNotation": "C:100.0%[S:100.0%,D:0.0%],F:0.0%,M:0.0%,n:1"
}
```

