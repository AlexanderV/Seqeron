# assess_protein_completeness

Assess assembly completeness with protein marker genes searched in the six-frame translation of the assembly (tblastn-style: neighbourhood-word two-hit seeding, BLOSUM62 11/1 local alignment, Karlin-Altschul E-value cut-off default 1e-3 as BUSCO tblastn; sumStatistics default true = tblastn -sum_stats sum-statistics E-values) and classify each marker with the compleasm rules (identity 0.4 protein default) into complete single-copy / duplicated / fragmented / missing; BUSCO percentages and C:S:D:F:M notation.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `assess_protein_completeness` |
| **Method ID** | `GenomeAssemblyAnalyzer.AssessProteinCompleteness` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Assess assembly completeness with protein marker genes searched in the six-frame translation of the assembly (tblastn-style: neighbourhood-word two-hit seeding, BLOSUM62 11/1 local alignment, Karlin-Altschul E-value cut-off default 1e-3 as BUSCO tblastn; sumStatistics default true = tblastn -sum_stats sum-statistics E-values) and classify each marker with the compleasm rules (identity 0.4 protein default) into complete single-copy / duplicated / fragmented / missing; BUSCO percentages and C:S:D:F:M notation.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.ProteinMarkers.cs#L79](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProteinMarkers.cs#L79)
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
| `sumStatistics` | boolean | No | tblastn -sum_stats (default true, as tblastn 2.12 and later, F370): E-values use the BLAST_LinkHsps sum statistics, so even a single HSP is evaluated with n = floor(frameLength/3) and the gap-decay divisor 0.9 (E ~ Spouge(raw, m, n)/0.9; e.g. raw 548, m 200, n 75, db 228: 4.4907e-78 against the plain 5.50e-76); false = the plain per-HSP Spouge E-value without HSP linking (pre-F370 behaviour). |
| `extension` | string | No | HSP extension engine: "blastXDrop" (default; the NCBI BLAST+ pipeline: two-hit ungapped X-drop ceil(7 ln2/lambda_u) from the marker's own composition (16 for a standard composition), preliminary gapped X-drop 38 with its E-value reaping, traceback X-drop 64, common-endpoint purge, containment; reproduces tblastn -comp_based_stats 0 HSP lists, weak HSPs included: identical full lists in 150/150, 130/130 and 109/110 corpus cases; falls back to exhaustive for twoHitWindow 0) or "exhaustive" (cluster-wise Smith-Waterman-Gotoh, any T/window). Case-insensitive. |
| `compositionBasedStatistics` | string | No | tblastn -comp_based_stats: "none" (0, plain BLOSUM62), "mode1" (1, composition-based statistics: the matrix is rescaled to the lambda of the pair composition), "mode2" (2, conditional compositional score matrix adjustment; default, as tblastn, with the blastXDrop extension) or "mode3" (3, unconditional adjustment); case-insensitive, also 0-3. Modes 1-3 realign every HSP from its gapped start with the adjusted matrix (x32 scaled integers, SEG-filtered subject window, kappa realignment), modes 2/3 use 5 x the E-value for the preliminary cut-off; reproduce the tblastn 2.12 HSP lists, scores and E-values of 110 composition-biased and 160 unbiased/near-identical cases at -evalue 10, 1 and 0.001. Omitted = mode2 with extension blastXDrop, none with exhaustive; an explicit mode1-3 needs blastXDrop. |
| `segFilter` | string | No | SEG filter of composition-based statistics: "segmasker" (default, what tblastn masks) or "none" (every segment of a left trim kept). (default: segmasker) |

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

## Notes (F370)

The default of `sumStatistics` is `true` since F370 (tblastn `-sum_stats true`): even a single-HSP E-value then differs from the plain Spouge value because `BLAST_LinkHsps` divides the traceback's frame length by 3 a second time (n = floor(frameLength/3)) and by the gap-decay divisor 0.9. Probe against tblastn 2.12.0 (single exon): raw 548 gives E 4.49e-78 (sum on) against 5.50e-76 (off), Spouge(548, m 200, n 75, db 228)/0.9 = 4.4907e-78. Pass `sumStatistics: false` for the pre-F370 plain Spouge E-value.

## References

- compleasm v0.2.6 (Huang & Li 2023); BUSCO `tblastn`; NCBI BLAST+ tblastn (word 3, T 13, window 40), `blast_stat.c` `blosum62_values`, `BLAST_SpougeStoE`. Oracle: `tools/review/oracles/B10/tblastn_protein_oracle.py`.
- [assess_completeness](assess_completeness.md)
