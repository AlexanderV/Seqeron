# assess_protein_completeness

Assess assembly completeness with protein marker genes searched in the six-frame translation of the assembly (tblastn-style: neighbourhood-word two-hit seeding, BLOSUM62 11/1 local alignment, Karlin-Altschul/Spouge E-value cut-off default 1e-3 as BUSCO tblastn) and classify each marker with the compleasm rules (identity 0.4 protein default) into complete single-copy / duplicated / fragmented / missing; BUSCO percentages and C:S:D:F:M notation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `assess_protein_completeness` |
| **Method ID** | `GenomeAssemblyAnalyzer.AssessProteinCompleteness` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Assess assembly completeness with protein marker genes searched in the six-frame translation of the assembly (tblastn-style: neighbourhood-word two-hit seeding, BLOSUM62 11/1 local alignment, Karlin-Altschul/Spouge E-value cut-off default 1e-3 as BUSCO tblastn) and classify each marker with the compleasm rules (identity 0.4 protein default) into complete single-copy / duplicated / fragmented / missing; BUSCO percentages and C:S:D:F:M notation.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.ProteinMarkers.cs#L47](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProteinMarkers.cs#L47)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly` | array<object> | Yes | Assembled nucleotide sequences (id, sequence). |
| `markerProteins` | array<object> | Yes | Marker proteins (geneId, amino-acid sequence). |
| `identityThreshold` | number | No | Identity threshold in [0, 1] (compleasm min_identity; protein default 0.4). |
| `coverageThreshold` | number | No | Aligned-fraction threshold for a complete hit in [0, 1] (compleasm min_complete; default 0.9). |
| `minLengthFraction` | number | No | Aligned fraction that makes a hit valid regardless of identity, in [0, 1] (compleasm min_length_percent; default 0.6). |
| `neighborhoodThreshold` | integer | No | Neighbourhood word score threshold T (default 13); at least 1. |
| `twoHitWindow` | integer | No | Two-hit window in residues (default 40); 0 = one-hit. |
| `maxEValue` | number | No | E-value cut-off (> 0; default 1e-3). |
| `geneticCode` | integer | No | NCBI genetic code (translation table) number of the six-frame translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange. |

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
| 1006 | Neighborhood threshold must be at least 1 |
| 1007 | Two-hit window must be non-negative |
| 1008 | E-value cut-off must be positive |

## Examples

### Example 1: One present and one absent protein marker

**Tool Call:**
```json
{
  "tool": "assess_protein_completeness",
  "arguments": {
    "assembly": [
      {
        "id": "scaf",
        "sequence": "ACGTTGCAATGAAAACTGCTTATATTGCTAAACAGCGTCAGATTTCTTTTGTTAAATCTCATTTTTCTCGTCAGCTGGAAGAACGTCTGGGTCTGATTGAAGTTCAGGCTCCTATTCTGTCTCGTGTTGGTGATGGTACTCAGGATAATCTGTCTGGTGCTGAAAAAGCTGTTCAGGTTAAAGTTAAAGCTCTGCCTGATGCTCAGTTTGAAGTTGTTCATTCTCTGGCTAAATGGAAACGTCAGACTCTGGGTCAGCATGATTTTTCTGCTGGTGAAGGTCTGTATTTGACCAG"
      }
    ],
    "markerProteins": [
      {
        "id": "m1",
        "sequence": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLY"
      },
      {
        "id": "m2",
        "sequence": "WWCCHHMMWWCCHHMMWWCCHHMMWWCCHH"
      }
    ]
  }
}
```

**Response** (`bitScore` / `eValue` are computed values, not fixed in this example):
```json
{
  "totalGenes": 2,
  "complete": 1,
  "completeSingleCopy": 1,
  "completeDuplicated": 0,
  "fragmented": 0,
  "missing": 1,
  "completenessPercent": 50.0,
  "duplicationPercent": 0.0,
  "buscoNotation": "C:50.0%[S:50.0%,D:0.0%],F:0.0%,M:50.0%,n:2"
}
```

## References

- compleasm v0.2.6 (Huang & Li 2023); BUSCO `tblastn`; NCBI BLAST+ tblastn (word 3, T 13, window 40), `blast_stat.c` `blosum62_values`, `BLAST_SpougeStoE`. Oracle: `tools/review/oracles/B10/tblastn_protein_oracle.py`.
- [assess_completeness](assess_completeness.md)
