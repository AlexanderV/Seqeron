# find_reciprocal_best_hits

Reciprocal best hits (RBH) between two genomes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_reciprocal_best_hits` |
| **Method ID** | `ComparativeGenomics.FindReciprocalBestHits` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds **reciprocal best hits** (RBH) between two genomes — a stricter ortholog
criterion than one-directional best hits: a gene pair is returned only when each gene
is the other's best hit. Each gene's `sequence` must be populated and gene ids must be
unique within a genome.

- `method: "kmer"` (default): alignment-free 5-mer Jaccard ranking with `minIdentity` and
  `minCoverage`; for coding sequences of closely related genomes.
- `method: "protein_alignment"`: Moreno-Hagelsieb & Latimer (2008) on amino-acid sequences
  (Smith-Waterman BLOSUM62 as `blastp -use_sw_tback`, with composition-based statistics
  `compositionBasedStatistics`, default 2; best hit by bit score then E-value; `maxEValue`, `minCoverage`).
  `searchAlgorithm`: `blastp_sw_tback` (default) selects subjects with the word-seeded `blastp` search and aligns them by
  Smith-Waterman (`blastp -use_sw_tback`); `blastp` uses the X-drop traceback; `exhaustive` aligns every pair (slow).
  The query is soft masked as the paper recommends (`-seg yes -soft_masking true`: low-complexity words are not seeded,
  alignments use the unmasked query); `exhaustive` has no seeding and is unaffected.
- `method: "nucleotide_alignment"`: the same rules on nucleotide sequences aligned as `blastn -task blastn`
  (+2/−3, gap 5/2, 11-mer words, both strands, DUST soft masking `dust`); `maxEValue`, `minCoverage`.

`method: hits` applies the reciprocal-best-hit rules to precomputed `hits1To2` / `hits2To1` (the objects of [search_homology_hits](search_homology_hits.md), or BLAST output mapped to them); the gene lists are then not needed.

## Core Documentation Reference

- Source: [ComparativeGenomics.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs), [ComparativeGenomics.Orthology.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Orthology.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome1Genes` | object[] | No | Genes of genome 1 (with sequence; not used by method 'hits'). |
| `genome2Genes` | object[] | No | Genes of genome 2 (with sequence; not used by method 'hits'). |
| `minIdentity` | number | No | Minimum 5-mer Jaccard identity, method 'kmer' only (default 0.3). |
| `minCoverage` | number | No | Minimum coverage of at least one of the two sequences (default 0.5). |
| `method` | string | No | 'kmer' (default), 'protein_alignment', 'nucleotide_alignment' or 'hits'. |
| `maxEValue` | number | No | Maximum E-value, alignment methods and 'hits' only (default 1e-6). |
| `compositionBasedStatistics` | integer | No | BLASTP -comp_based_stats of the protein search, method 'protein_alignment' only: 0 plain BLOSUM62, 1 composition-based statistics, 2 conditional compositional matrix adjustment (default, as blastp), 3 unconditional adjustment. |
| `dust` | boolean | No | BLASTN DUST filtering of the query (soft mask), method 'nucleotide_alignment' only (default true, as blastn). |
| `hits1To2` | object[] | No | Precomputed hits of genome-1 queries against genome 2, method 'hits' only. |
| `hits2To1` | object[] | No | Precomputed hits of genome-2 queries against genome 1, method 'hits' only. |
| `searchAlgorithm` | string | No | Protein search, method 'protein_alignment' only: 'blastp_sw_tback' (default; word-seeded blastp with Smith-Waterman final alignment), 'blastp' (X-drop) or 'exhaustive'. |

A Gene is `{ id, genomeId, start, end, strand, sequence }`.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | `{ gene1Id, gene2Id, identity, coverage, alignmentLength }` |

## Errors

Unknown `method` or a gene id repeated within one genome is an argument error; empty gene lists yield an empty result.

## Examples

### Example 1: Two reciprocal best hits

**User Prompt:**
> Find reciprocal best hits between two genomes with pairwise-identical genes.

**Expected Tool Call:**
```json
{
  "tool": "find_reciprocal_best_hits",
  "arguments": { "genome1Genes": [ { "id": "a1", "genomeId": "G1", "start": 0, "end": 14, "strand": "+", "sequence": "ACGTACGTACGTAC" }, { "id": "a2", "genomeId": "G1", "start": 0, "end": 16, "strand": "+", "sequence": "TTTTGGGGCCCCAAAA" } ], "genome2Genes": [ { "id": "b1", "genomeId": "G2", "start": 0, "end": 14, "strand": "+", "sequence": "ACGTACGTACGTAC" }, { "id": "b2", "genomeId": "G2", "start": 0, "end": 16, "strand": "+", "sequence": "TTTTGGGGCCCCAAAA" } ] }
}
```

**Response:**
```json
{ "items": [ { "gene1Id": "a1", "gene2Id": "b1" }, { "gene1Id": "a2", "gene2Id": "b2" } ] }
```

## Performance

- **Time Complexity:** O(|G1|·|G2|·L) (`kmer`); O(|G1|·|G2|·L²) (`protein_alignment`, exhaustive Smith-Waterman); seeded search over every gene pair (`nucleotide_alignment`).
- **Space Complexity:** O((|G1|+|G2|)·L) (`kmer`).

## See Also

- [find_orthologs](find_orthologs.md)
- [find_syntenic_blocks](find_syntenic_blocks.md)

> Nucleotide pairs of 50 nt or more must also be significant: BLASTN-style E-value ≤ 1e-6 (11-mer seed, ungapped segment, +2/−3), so chance 5-mer overlap of long genes is not a hit.
