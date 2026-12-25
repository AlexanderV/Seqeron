# align_gene_sequences

Centre-star alignment of gene sequences with parsimony-informative site count.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `align_gene_sequences` |
| **Method ID** | `PanGenomeAnalyzer.AlignGeneSequences / CountParsimonyInformativeSites` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Centre-star multiple alignment of the members of a gene cluster (the aligner of core_genome_alignment and select_phylogenetic_markers): centre = longest sequence, pairwise global alignment with affine gaps and BLASTN scores (proteins are scored by identity, not BLOSUM). Returns equal-length rows in input order and the number of parsimony-informative columns. With alignedInput=true the sequences are already aligned and only the columns are counted.

## Core Documentation Reference

- Source: [PanGenomeAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string[] | Yes | Sequences (gaps '-' and '.' are removed before aligning). |
| `sequenceType` | string | No | Alphabet of the informative-site count: 'auto' (default; IQ-TREE's detection), 'nucleotide' or 'protein'. |
| `alignedInput` | boolean | No | Sequences are already aligned (equal length): do not realign (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `aligned` | string[] | Equal-length rows in input order |
| `parsimonyInformativeSites` | integer | Columns with >= 2 states each in >= 2 rows |

## Errors

- At least one sequence is required.
- Aligned sequences must have equal length.
- Unknown sequenceType.

## Examples

### One internal gap run

```json
{"tool": "align_gene_sequences", "arguments": {"sequences": ["AAAACCCCGGGG", "AAAAGGGG"]}}
```

```json
{"aligned": ["AAAACCCCGGGG", "AAAA----GGGG"], "parsimonyInformativeSites": 0}
```

## See Also

- [core_genome_alignment](core_genome_alignment.md)
- [select_phylogenetic_markers](select_phylogenetic_markers.md)
