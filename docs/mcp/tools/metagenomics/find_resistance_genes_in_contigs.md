# find_resistance_genes_in_contigs

CARD RGI resistance-gene detection on nucleotide contigs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `find_resistance_genes_in_contigs` |
| **Method ID** | `MetagenomicsAnalyzer.FindResistanceGenesInContigs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

`rgi main -t contig` (RGI 6.0.8, BLAST, Prodigal):

1. ORF calling as RGI runs Prodigal 2.6.3: `-m -n -p single` when every contig has at least 20 000 nt, else (or with
   `lowQuality`) `-m -p meta`. Metagenomic mode uses the library's own pre-trained models (Prodigal's are GPL-3.0), so
   its gene calls can differ from Prodigal's.
2. Protein homolog / variant / overexpression models on the ORF proteins (as `find_resistance_genes` with `rgiModels`).
3. Strict homolog hits of 100 % identity are nudged to Perfect (ORF extended upstream, or trimmed to a complete
   reference gene given by `dnaSequence`); `includeNudge` additionally promotes Loose hits of at least 95 % identity.
4. `rrna_gene_variant` models on the contigs.

When no ORF is found on any contig, nothing is reported (as RGI).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.RgiContigs.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.RgiContigs.cs)
- Algorithm: [Antibiotic_Resistance_Detection.md](../../../algorithms/Metagenomics/Antibiotic_Resistance_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | `{ geneId, sequence }`[] | Yes | Contig name and IUPAC nucleotide sequence. |
| `rgiModels` | `{ modelType, id, sequence, name, antibioticClass, bitScoreCutoff, snps?, dnaSequence?, isPartial? }`[] | Yes | CARD models. |
| `lowQuality` | boolean | No (false) | `--low_quality`. |
| `includeLoose` | boolean | No (false) | `--include_loose`. |
| `includeNudge` | boolean | No (false) | `--include_nudge`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `metagenomic` | boolean | ORFs were called in metagenomic mode. |
| `orfs[]` | object | `orfId` (`{contig}_{n}`), `contigId`, `start`, `end` (1-based inclusive), `strand`, `partial`, `proteinSequence`. |
| `hits[].hit` | object | As an item of `find_resistance_genes`; `geneId` is the ORF id (rRNA: the contig id). |
| `hits[].contigId`, `start`, `end`, `strand` | | Contig coordinates RGI reports (protein hits). |
| `hits[].note`, `possibleStart`, `possibleEnd`, `possibleProteinSequence`, `missedBases` | or null | Nudge columns of RGI. |

## Errors

No contig, an empty contig, a non-IUPAC symbol, a repeated contig name, an unknown `modelType` or unreadable SNP.

## Example

**User Prompt:**
> Which CARD genes are on these assembled contigs?

**Call:**
```json
{ "contigs": [ { "geneId": "c1", "sequence": "..." } ],
  "rgiModels": [ { "modelType": "protein_homolog", "id": "7", "sequence": "MKT...", "name": "geneA", "antibioticClass": "beta-lactam", "bitScoreCutoff": 500 } ] }
```

## References

- Alcock B.P. et al. (2023) Nucleic Acids Res. 51:D690 (CARD / RGI).
- Hyatt D. et al. (2010) BMC Bioinformatics 11:119 (Prodigal).

## See Also

- [find_resistance_genes](find_resistance_genes.md)
