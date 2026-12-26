# find_protein_marker_hits

Lists the local alignments of one protein marker to the six-frame translation of an assembly (tblastn): BLAST+ neighbourhood-word seeding (word 3, BLOSUM62 threshold T 13, two-hit window 40), HSP extension by the NCBI BLAST+ protein pipeline (two-hit ungapped X-drop, preliminary gapped X-drop 15 bits, traceback X-drop 25 bits, interval-tree containment; extension = exhaustive selects one BLOSUM62 affine-gap (11 + k) Smith-Waterman per triggered diagonal cluster), NCBI BLOSUM62 11/1 Karlin-Altschul bit score and E-value (n = total assembly length / 3, N = sequences; with sumStatistics (default true, tblastn -sum_stats) the BLAST_LinkHsps sum-statistics E-value: n = floor(frameLength/3), divided by the gap-decay factor 0.9, and HSPs on one strand of a sequence are linked into a sum E-value). Hits have 0-based inclusive forward-strand nucleotide coordinates, 0-based marker (residue) coordinates, identity and aligned fraction of the marker; the strand is - for frames -1..-3. maxEValue (default 1e-3, BUSCO tblastn) discards larger E-values.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_protein_marker_hits` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindProteinMarkerHits` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Lists the local alignments of one protein marker to the six-frame translation of an assembly (tblastn): BLAST+ neighbourhood-word seeding (word 3, BLOSUM62 threshold T 13, two-hit window 40), HSP extension by the NCBI BLAST+ protein pipeline (two-hit ungapped X-drop, preliminary gapped X-drop 15 bits, traceback X-drop 25 bits, interval-tree containment; extension = exhaustive selects one BLOSUM62 affine-gap (11 + k) Smith-Waterman per triggered diagonal cluster), NCBI BLOSUM62 11/1 Karlin-Altschul bit score and E-value (n = total assembly length / 3, N = sequences; with sumStatistics (default true, tblastn -sum_stats) the BLAST_LinkHsps sum-statistics E-value: n = floor(frameLength/3), divided by the gap-decay factor 0.9, and HSPs on one strand of a sequence are linked into a sum E-value). Hits have 0-based inclusive forward-strand nucleotide coordinates, 0-based marker (residue) coordinates, identity and aligned fraction of the marker; the strand is - for frames -1..-3. maxEValue (default 1e-3, BUSCO tblastn) discards larger E-values.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.ProteinMarkers.cs#L157](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.ProteinMarkers.cs#L157)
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
| `sumStatistics` | boolean | No | tblastn -sum_stats (default true, as tblastn 2.12 and later, F370): E-values use the BLAST_LinkHsps sum statistics, so even a single HSP is evaluated with n = floor(frameLength/3) and the gap-decay divisor 0.9 (E ~ Spouge(raw, m, n)/0.9; e.g. raw 548, m 200, n 75, db 228: 4.4907e-78 against the plain 5.50e-76); false = the plain per-HSP Spouge E-value without HSP linking (pre-F370 behaviour). |
| `extension` | string | No | HSP extension engine: "blastXDrop" (default; the NCBI BLAST+ pipeline: two-hit ungapped X-drop ceil(7 ln2/lambda_u) from the marker's own composition (16 for a standard composition), preliminary gapped X-drop 38 with its E-value reaping, traceback X-drop 64, common-endpoint purge, containment; reproduces tblastn -comp_based_stats 0 HSP lists, weak HSPs included: identical full lists in 150/150, 130/130 and 109/110 corpus cases; falls back to exhaustive for twoHitWindow 0) or "exhaustive" (cluster-wise Smith-Waterman-Gotoh, any T/window). Case-insensitive. |
| `compositionBasedStatistics` | string | No | tblastn -comp_based_stats: "none" (0, plain BLOSUM62), "mode1" (1, composition-based statistics: the matrix is rescaled to the lambda of the pair composition), "mode2" (2, conditional compositional score matrix adjustment; default, as tblastn, with the blastXDrop extension) or "mode3" (3, unconditional adjustment); case-insensitive, also 0-3. Modes 1-3 realign every HSP from its gapped start with the adjusted matrix (x32 scaled integers, SEG-filtered subject window, kappa realignment), modes 2/3 use 5 x the E-value for the preliminary cut-off; reproduce the tblastn 2.12 HSP lists, scores and E-values of 110 composition-biased and 160 unbiased/near-identical cases at -evalue 10, 1 and 0.001. Omitted = mode2 with extension blastXDrop, none with exhaustive; an explicit mode1-3 needs blastXDrop. |
| `segFilter` | string | No | SEG filter of composition-based statistics: "segmasker" (default, what tblastn masks) or "none" (every segment of a left trim kept). (default: segmasker) |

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

**Response** (`bitScore` / `eValue` omitted here; with the default `sumStatistics = true` the E-value is the sum-statistics value, with `sumStatistics = false` the plain Spouge value):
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

## Notes (F3950-F3952)

Words use the BLAST+ toolkit BLOSUM62 (X scores -1) and marker words containing B, Z or X are seeded. Ambiguous codons of the assembly are scored as X (never B/J/Z) and, as in `tblastn`, seeding reads the 2-bit packed contig. Weak HSPs are not dropped before HSP linking.

## Notes (F370)

The default of `sumStatistics` is `true` since F370 (tblastn `-sum_stats true`): even a single-HSP E-value then differs from the plain Spouge value because `BLAST_LinkHsps` divides the traceback's frame length by 3 a second time (n = floor(frameLength/3)) and by the gap-decay divisor 0.9. Probe against tblastn 2.12.0 (single exon): raw 548 gives E 4.49e-78 (sum on) against 5.50e-76 (off), Spouge(548, m 200, n 75, db 228)/0.9 = 4.4907e-78. Pass `sumStatistics: false` for the pre-F370 plain Spouge E-value.

## References

- compleasm v0.2.6 (Huang & Li 2023); BUSCO `tblastn`; NCBI BLAST+ tblastn (word 3, T 13, window 40), `blast_stat.c` `blosum62_values`, `BLAST_SpougeStoE`. Oracle: `tools/review/oracles/B10/tblastn_protein_oracle.py`.
- [assess_completeness](assess_completeness.md)
