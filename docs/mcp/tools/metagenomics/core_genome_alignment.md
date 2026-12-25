# core_genome_alignment

Build a per-genome core-genome alignment block.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `core_genome_alignment` |
| **Method ID** | `PanGenomeAnalyzer.CreateCoreGenomeAlignment` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Each supplied core cluster is aligned across all genomes (centre-star: longest member as centre,
pairwise global affine alignment, BLASTN scores) and the per-cluster alignments are concatenated in
cluster order; the requested genome's row is returned (Roary `MergeMultifastaAlignments`). A genome
without a gene of a cluster gets gaps of that cluster's width; clusters with two or more genes of one
genome (paralogs) or with unresolvable gene ids are left out. All genomes' rows have the same length.
An unknown genome id yields an empty string. A member whose `geneStrands` entry is `-` (from
`cluster_genes`) is reverse-complemented before alignment.

Without `genomeId`, `result` is empty and `rows` holds `{ genomeId, alignment }` for every genome.

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.cs#L1672](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.cs#L1672)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genomes` | object[] | Yes | Genomes (id + ordered list of genes). |
| `coreClusters` | object[] | Yes | Core gene clusters (e.g. from core_gene_clusters). |
| `genomeId` | string | No | Genome id to extract the alignment block for; omit for all genomes. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `result` | string | The genome's row of the concatenated core alignment (`""` if the genome is absent). |
| `rows` | array or null | All genomes, when `genomeId` is omitted |

## Errors

None. An unknown genome id yields an empty string.

## Example

**User Prompt:**
> Build g1's core-genome alignment block from clusters c1 (gene1 = ATGC) and c2 (gene2 = GCTA).

**Response:**
```json
{ "result": "ATGCGCTA" }
```

## References

- [PanGenomeAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.cs) — `CreateCoreGenomeAlignment`
- Page A.J. et al. (2015) Bioinformatics 31:3691 (Roary).

## See Also

- [core_gene_clusters](core_gene_clusters.md)
- [select_phylogenetic_markers](select_phylogenetic_markers.md)
