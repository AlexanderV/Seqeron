# find_spliced_protein_hits

Aligns one protein marker to an assembly with splicing (miniprot model): tblastn-style seed hits (E-value <= seedMaxEValue) define genomic windows on either strand; the window is aligned by a local spliced dynamic programme with BLOSUM62 matches, affine protein gaps (11 + k), codon deletions, frameshifts (23) and introns in phase 0, 1 and 2 (intron open 29 + donor/acceptor penalties by signal: GT..AG 0, GT weak context 8, GC donor 15, AT..AC 21, other 30). Returns per locus the exon list (0-based inclusive contig coordinates and marker residue ranges), the intron signals (e.g. GT-AG), score, identity and marker coverage, and the miniprot stop accounting: stopCodons (n_stop, in-frame stop codons in match columns, deleted codons and joined codons of split residues; > 0 = frame-disrupted / pseudogene-like), exonStopCodons (per exon), distStop (dist_stop: nucleotides from the alignment end to the nearest in-frame stop downstream within the window, -1 none) and terminalStop (the stop_codon feature: the 3 nt after the last exon, present when the alignment reaches the marker end and the next codon is a stop, else null). compleasm ignores stops, so they do not change the completeness classification.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `find_spliced_protein_hits` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindSplicedProteinHits` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Aligns one protein marker to an assembly with splicing (miniprot model): tblastn-style seed hits (E-value <= seedMaxEValue) define genomic windows on either strand; the window is aligned by a local spliced dynamic programme with BLOSUM62 matches, affine protein gaps (11 + k), codon deletions, frameshifts (23) and introns in phase 0, 1 and 2 (intron open 29 + donor/acceptor penalties by signal: GT..AG 0, GT weak context 8, GC donor 15, AT..AC 21, other 30). Returns per locus the exon list (0-based inclusive contig coordinates and marker residue ranges), the intron signals (e.g. GT-AG), score, identity and marker coverage, and the miniprot stop accounting: stopCodons (n_stop, in-frame stop codons in match columns, deleted codons and joined codons of split residues; > 0 = frame-disrupted / pseudogene-like), exonStopCodons (per exon), distStop (dist_stop: nucleotides from the alignment end to the nearest in-frame stop downstream within the window, -1 none) and terminalStop (the stop_codon feature: the 3 nt after the last exon, present when the alignment reaches the marker end and the next codon is a stop, else null). compleasm ignores stops, so they do not change the completeness classification.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L489](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L489)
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
| `items` | array<object> | Per locus: `hit`, `score`, `exons`, `introns`, `frameshifts` and the miniprot stop accounting `stopCodons` (n_stop), `distStop` (dist_stop, -1 none), `terminalStop` (stop_codon feature or null), `exonStopCodons` (per exon n_stop). |

## Stop accounting (R3-WP6b)

Ported from lh3/miniprot `align.c` (`mp_extra_cal`: `n_stop` counts in-frame stop codons in M columns, D columns and joined phase-1/2 codons; `mp_extra_stop`: `dist_stop`) and `format.c` (`mp_write_gff`: `has_stop = qe == qlen && dist_stop == 0` emits a `stop_codon` feature after the last CDS). compleasm (`compleasm.py` v0.2.6) ignores stops (it parses Identity, Positive and frameshifts), so classification is unchanged. Oracle: `tools/review/oracles/B10/spliced_protein_oracle.py` (stops mode, 48 genes).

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
