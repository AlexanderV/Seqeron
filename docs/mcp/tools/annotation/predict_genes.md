# predict_genes

Predict gene annotations from a DNA sequence using ORF-based heuristics.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `predict_genes` |
| **Method ID** | `GenomeAnnotator.PredictGenes` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds ORFs of at least `minOrfLength` amino acids on both strands (start codon required), orders them
by start position, and emits one gene annotation per ORF. Every predicted gene is typed `CDS` with
product `hypothetical protein`, a strand of `+` (forward) or `-` (reverse), and a sequential id
`{prefix}_{n:D4}` (e.g. `gene_0001`). The `attributes` map carries `frame`, `protein_length` (the
translated length excluding the stop), and `translation` (the protein, ending with `*`).

## Core Documentation Reference

- Source: [GenomeAnnotator.cs#L522](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/GenomeAnnotator.cs#L522)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `dnaSequence` | string | Yes | — | DNA sequence to annotate |
| `minOrfLength` | integer | No | 100 | Minimum ORF length in amino acids |
| `prefix` | string | No | gene | Gene identifier prefix |
| `translationTable` | integer | No | 11 | Prodigal `-g` translation table (NCBI 1-25 except 7, 8, 17-20): stop codons (table 4: TGA = Trp), Prodigal's start-codon subset and the coding model; identical to `prodigal -g` (training file and gene sets bit-/set-identical on E. coli, S. enterica and B. fragilis). Table 24 (Prodigal stops at TGA, NCBI: Trp) is followed in every start-selection mode |
| `additionalRecords` | string[] | No | — | Further records of a multi-record input (`dnaSequence` is record 0): one model is trained on Prodigal's spacer-joined concatenation (`TTAATTAATTAA` between and after the records), genes are predicted per record (record-local coordinates, ids restart per record); the result then carries `recordIndices` |
| `startSelection` | string | No | LongestOrf | `LongestOrf` (most upstream ATG/GTG/TTG per stop), `ProdigalScore` (per stop the start with the best Prodigal coding + RBS log-odds + start-type + upstream score), `ProdigalDynamicProgramming` (Prodigal's complete gene model) or `Metagenomic` (Prodigal `-p meta` procedure with the library's 49 built-in clean-room models: no training on the input, any contig length, the model with the best gene-model score inside Prodigal's GC window wins; genes carry `partial` and `model` attributes; `translationTable` is ignored; held-out stop-match F1 0.9459 vs Prodigal meta 0.9426, Evidence F67). The Prodigal modes train on the input genome (>= 20000 nt) and, on E. coli K-12 and S. enterica Typhi CT18, reproduce Prodigal V2.6.3 (DP mode: 4314/4314 and 4676/4676 genes identical); genomes without Shine-Dalgarno usage (e.g. Bacteroides) use Prodigal's motif-discovery start model (B. fragilis chromosome: 4284/4284 identical) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `genes` | array | `{ geneId, start, end, strand, type, product, attributes }` per predicted gene |
| `recordIndices` | integer[] \| null | Multi-record input only: 0-based record index of each gene, parallel to `genes` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | startSelection must be LongestOrf, ProdigalScore, ProdigalDynamicProgramming or Metagenomic |
| 1001 | Prodigal modes: sequence (all records together) shorter than 20000 nt (nothing to train on) |
| 1001 | translationTable not in 1-25 except 7, 8, 17-20 (or 24 with an ORF-scan mode); empty record |

## Examples

### Example 1: Single forward gene

`ATG` + 297 `A` + `TAA` (a 100-aa ORF), `minOrfLength=50` → one `CDS` gene `gene_0001` on the `+`
strand spanning 0..303.

**Response:**
```json
{ "genes": [ { "geneId": "gene_0001", "start": 0, "end": 303, "strand": "+", "type": "CDS", "product": "hypothetical protein" } ] }
```

### Example 2: Two genes get sequential ids

Two ORFs separated by a spacer, `prefix="test"` → `test_0001`, `test_0002`.

## Performance

- **Time Complexity:** O(n) ORF scan + O(k log k) ordering
- **Space Complexity:** O(k)

## See Also

- [find_orfs](find_orfs.md) - Underlying ORF detection
- [to_gff3](to_gff3.md) - Serialize predicted genes to GFF3
- [predict_gene_structure](predict_gene_structure.md) - Splice-aware gene structure
