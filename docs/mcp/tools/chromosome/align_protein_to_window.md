# align_protein_to_window

Local spliced alignment of one protein to one nucleotide window on the coding strand with the miniprot scoring model of find_spliced_protein_hits (BLOSUM62 residue-codon scores, protein gap 11 + k, frameshift / stop 23, introns in phase 0/1/2 at 29 + donor + acceptor penalties by splice signal). Returns the best alignment (score, 0-based inclusive nucleotide and residue spans, identities, frameshifts, exons with their residue ranges, introns, stopCodons / exonStopCodons / distStop / hasTerminalStop as miniprot n_stop, dist_stop and the terminal stop_codon rule) or aligned = false when no positive alignment exists. minIntron is the shortest intron allowed; the window may hold at most 6,000,000 nucleotides x residues.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `align_protein_to_window` |
| **Method ID** | `GenomeAssemblyAnalyzer.AlignProteinToWindow` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Local spliced alignment of one protein to one nucleotide window on the coding strand with the miniprot scoring model of find_spliced_protein_hits (BLOSUM62 residue-codon scores, protein gap 11 + k, frameshift / stop 23, introns in phase 0/1/2 at 29 + donor + acceptor penalties by splice signal). Returns the best alignment (score, 0-based inclusive nucleotide and residue spans, identities, frameshifts, exons with their residue ranges, introns, stopCodons / exonStopCodons / distStop / hasTerminalStop as miniprot n_stop, dist_stop and the terminal stop_codon rule) or aligned = false when no positive alignment exists. minIntron is the shortest intron allowed; the window may hold at most 6,000,000 nucleotides x residues.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L101](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L101)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `protein` | string | Yes | Protein (amino-acid letters). |
| `nucleotides` | string | Yes | Nucleotide window on the coding strand. |
| `minIntron` | integer | No | Minimum intron length in nucleotides (default 30, at least 4). (default: SourceGa.DefaultSplicedMinIntron) |
| `geneticCode` | integer | No | NCBI genetic code (translation table) number of the codon scoring, default 1 = Standard. (default: 1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `aligned` | boolean | see the tool description |
| `score` | integer | see the tool description |
| `nucStart` | integer | see the tool description |
| `nucEnd` | integer | see the tool description |
| `residueStart` | integer | see the tool description |
| `residueEnd` | integer | see the tool description |
| `identities` | integer | see the tool description |
| `frameshifts` | integer | see the tool description |
| `exons` | array | see the tool description |
| `introns` | array | see the tool description |
| `stopCodons` | integer | miniprot n_stop: in-frame stop codons in match columns, deleted codons and joined split-residue codons |
| `distStop` | integer | miniprot dist_stop: nucleotides from the alignment end to the closest in-frame stop downstream within the window, -1 none |
| `hasTerminalStop` | boolean | alignment reaches the protein end and the next codon is a stop (miniprot stop_codon feature) |
| `exonStopCodons` | array | per-exon n_stop |

## Stop accounting (R3-WP6b)

Ported from lh3/miniprot `align.c` (`mp_extra_cal`: `n_stop` counts in-frame stop codons in M columns, D columns and joined phase-1/2 codons; `mp_extra_stop`: `dist_stop`) and `format.c` (`mp_write_gff`: `has_stop = qe == qlen && dist_stop == 0` emits a `stop_codon` feature after the last CDS). compleasm (`compleasm.py` v0.2.6) ignores stops (it parses Identity, Positive and frameshifts), so classification is unchanged. Oracle: `tools/review/oracles/B10/spliced_protein_oracle.py` (stops mode, 48 genes).

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- miniprot `nasw*.c` (Li 2023); oracle `tools/review/oracles/B10/spliced_protein_oracle.py`.
