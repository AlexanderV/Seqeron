# find_protein_marker_hits

Lists the local alignments of one protein marker to the six-frame translation of an assembly (tblastn): BLAST+ neighbourhood-word seeding (word 3, BLOSUM62 threshold T 13, two-hit window 40), BLOSUM62 affine-gap (11 + k) local alignment per triggered diagonal cluster, NCBI BLOSUM62 11/1 Karlin-Altschul bit score and Spouge finite-size-corrected E-value (n = translated frame length, scaled by assembly length / 3). Hits have 0-based inclusive forward-strand nucleotide coordinates, 0-based marker (residue) coordinates, identity and aligned fraction of the marker; the strand is - for frames -1..-3. maxEValue (default 1e-3, BUSCO tblastn) discards larger E-values.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_protein_marker_hits` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindProteinMarkerHits` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Lists the local alignments of one protein marker to the six-frame translation of an assembly (tblastn): BLAST+ neighbourhood-word seeding (word 3, BLOSUM62 threshold T 13, two-hit window 40), BLOSUM62 affine-gap (11 + k) local alignment per triggered diagonal cluster, NCBI BLOSUM62 11/1 Karlin-Altschul bit score and Spouge finite-size-corrected E-value (n = translated frame length, scaled by assembly length / 3). Hits have 0-based inclusive forward-strand nucleotide coordinates, 0-based marker (residue) coordinates, identity and aligned fraction of the marker; the strand is - for frames -1..-3. maxEValue (default 1e-3, BUSCO tblastn) discards larger E-values.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.ProteinMarkers.cs#L110](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProteinMarkers.cs#L110)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `markerSequence` | string | Yes | Marker protein sequence (amino-acid letters, non-empty). |
| `assembly` | array<object> | Yes | Assembled nucleotide sequences (id, sequence). |
| `neighborhoodThreshold` | integer | No | Neighbourhood word score threshold T (BLAST+ tblastn default 13); at least 1. |
| `twoHitWindow` | integer | No | Two-hit window in residues (BLAST+ default 40); 0 = one-hit seeding. |
| `maxEValue` | number | No | E-value cut-off (> 0; default 1e-3 as BUSCO tblastn; BLAST+ default 10). |
| `geneticCode` | integer | No | NCBI genetic code (translation table) number of the six-frame translation, default 1 = Standard; e.g. 4 Mycoplasma (TGA = W), 11 bacterial, 2 vertebrate mitochondrial; tblastn -db_gencode. Unknown number = ArgumentOutOfRange. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array<object> | |

## Errors

| Code | Message |
|------|---------|
| 1001 | Marker sequence cannot be null |
| 1002 | Assembly cannot be null |
| 1003 | Neighborhood threshold must be at least 1 |
| 1004 | Two-hit window must be non-negative |
| 1005 | E-value cut-off must be positive |

## Examples

### Example 1: Protein marker back-translated into [8, 277] of an assembly sequence

**Tool Call:**
```json
{
  "tool": "find_protein_marker_hits",
  "arguments": {
    "markerSequence": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLY",
    "assembly": [
      {
        "id": "scaf",
        "sequence": "ACGTTGCAATGAAAACTGCTTATATTGCTAAACAGCGTCAGATTTCTTTTGTTAAATCTCATTTTTCTCGTCAGCTGGAAGAACGTCTGGGTCTGATTGAAGTTCAGGCTCCTATTCTGTCTCGTGTTGGTGATGGTACTCAGGATAATCTGTCTGGTGCTGAAAAAGCTGTTCAGGTTAAAGTTAAAGCTCTGCCTGATGCTCAGTTTGAAGTTGTTCATTCTCTGGCTAAATGGAAACGTCAGACTCTGGGTCAGCATGATTTTTCTGCTGGTGAAGGTCTGTATTTGACCAG"
      }
    ]
  }
}
```

**Response** (`bitScore` / `eValue` omitted here):
```json
{
  "items": [
    {
      "sequenceId": "scaf",
      "strand": "+",
      "start": 8,
      "end": 286,
      "markerStart": 0,
      "markerEnd": 92,
      "identity": 1.0,
      "coverage": 1.0
    }
  ]
}
```

## References

- compleasm v0.2.6 (Huang & Li 2023); BUSCO `tblastn`; NCBI BLAST+ tblastn (word 3, T 13, window 40), `blast_stat.c` `blosum62_values`, `BLAST_SpougeStoE`. Oracle: `tools/review/oracles/B10/tblastn_protein_oracle.py`.
- [assess_completeness](assess_completeness.md)
