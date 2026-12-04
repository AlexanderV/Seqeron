# align_protein_to_window

Local spliced alignment of one protein to one nucleotide window on the coding strand with the miniprot scoring model of find_spliced_protein_hits (BLOSUM62 residue-codon scores, protein gap 11 + k, frameshift / stop 23, introns in phase 0/1/2 at 29 + donor + acceptor penalties by splice signal). Returns the best alignment (score, 0-based inclusive nucleotide and residue spans, identities, frameshifts, exons with their residue ranges, introns) or aligned = false when no positive alignment exists. minIntron is the shortest intron allowed; the window may hold at most 6,000,000 nucleotides x residues.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `align_protein_to_window` |
| **Method ID** | `GenomeAssemblyAnalyzer.AlignProteinToWindow` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Local spliced alignment of one protein to one nucleotide window on the coding strand with the miniprot scoring model of find_spliced_protein_hits (BLOSUM62 residue-codon scores, protein gap 11 + k, frameshift / stop 23, introns in phase 0/1/2 at 29 + donor + acceptor penalties by splice signal). Returns the best alignment (score, 0-based inclusive nucleotide and residue spans, identities, frameshifts, exons with their residue ranges, introns) or aligned = false when no positive alignment exists. minIntron is the shortest intron allowed; the window may hold at most 6,000,000 nucleotides x residues.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L95](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs#L95)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `protein` | string | Yes | Protein (amino-acid letters). |
| `nucleotides` | string | Yes | Nucleotide window on the coding strand. |
| `minIntron` | integer | No | Minimum intron length in nucleotides (default 30). (default: SourceGa.DefaultSplicedMinIntron) |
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

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value or invalid combination); the message names the parameter |

## References

- miniprot `nasw*.c` (Li 2023); oracle `tools/review/oracles/B10/spliced_protein_oracle.py`.
