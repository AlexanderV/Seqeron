# find_spliced_protein_hits

Aligns one protein marker to an assembly with splicing (miniprot model): tblastn-style seed hits (E-value <= seedMaxEValue) define genomic windows on either strand; the window is aligned by a local spliced dynamic programme with BLOSUM62 matches, affine protein gaps (11 + k), codon deletions, frameshifts (23) and introns in phase 0, 1 and 2 (intron open 29 + donor/acceptor penalties by signal: GT..AG 0, GT weak context 8, GC donor 15, AT..AC 21, other 30). Returns per locus the exon list (0-based inclusive contig coordinates and marker residue ranges), the intron signals (e.g. GT-AG), score, identity and marker coverage.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_spliced_protein_hits` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindSplicedProteinHits` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Aligns one protein marker to an assembly with splicing (miniprot model): tblastn-style seed hits (E-value <= seedMaxEValue) define genomic windows on either strand; the window is aligned by a local spliced dynamic programme with BLOSUM62 matches, affine protein gaps (11 + k), codon deletions, frameshifts (23) and introns in phase 0, 1 and 2 (intron open 29 + donor/acceptor penalties by signal: GT..AG 0, GT weak context 8, GC donor 15, AT..AC 21, other 30). Returns per locus the exon list (0-based inclusive contig coordinates and marker residue ranges), the intron signals (e.g. GT-AG), score, identity and marker coverage.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L448](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L448)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `markerSequence` | string | Yes | Marker protein sequence (amino-acid letters, non-empty). |
| `assembly` | array<object> | Yes | Assembled nucleotide sequences (id, sequence). |
| `minIntron` | integer | No | Minimum intron length (default 30; at least 4). |
| `maxIntron` | integer | No | Maximum intron length for window sizing (default 10000; at least minIntron). |
| `seedMaxEValue` | number | No | E-value cut-off of the seed hits (> 0; default 1e-3). |
| `geneticCode` | integer | No | NCBI genetic code (translation table) number of the spliced codon scoring and seed translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | |

## Errors

| Code | Message |
|------|---------|
| 1001 | Marker sequence cannot be null |
| 1002 | Assembly cannot be null |
| 1003 | Minimum intron length must be at least 4 |
| 1004 | Maximum intron length cannot be below the minimum |
| 1005 | Seed E-value cut-off must be positive |

## Examples

### Example 1: Gene with one GT-AG intron

**Tool Call:**
```json
{
  "markerSequence": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLY",
  "assembly": [
    {
      "id": "scaf",
      "sequence": "<contig with a two-exon gene, see the algorithm document>"
    }
  ]
}
```
