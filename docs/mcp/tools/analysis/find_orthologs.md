# find_orthologs

Reciprocal-best-hit ortholog pairs between two genomes (alignment-free ranking).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_orthologs` |
| **Method ID** | `ComparativeGenomics.FindOrthologs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Finds **ortholog pairs** between two genomes by 5-mer Jaccard similarity of the gene
sequences, keeping mutual best hits above `minIdentity` and `minCoverage`. Each gene's
`sequence` must be populated. Each pair reports the two gene ids, the identity,
coverage and alignment length (the shorter sequence length; no alignment is computed).

5-mer ranking suits closely related sequences; diverged proteins share few 5-mers and are missed (use an alignment
method for them).

`method` selects the ranking: `kmer` (default), `protein_alignment` or `nucleotide_alignment`, as in [find_reciprocal_best_hits](find_reciprocal_best_hits.md). In-paralog groups: [find_inparanoid_groups](find_inparanoid_groups.md).

## Core Documentation Reference

- Source: [ComparativeGenomics.cs#L468](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs#L468)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome1Genes` | object[] | Yes | Genes of genome 1 (with sequence). |
| `genome2Genes` | object[] | Yes | Genes of genome 2 (with sequence). |
| `minIdentity` | number | No | Minimum 5-mer Jaccard identity, method 'kmer' only (default 0.3). |
| `minCoverage` | number | No | Minimum coverage (default 0.5). |
| `method` | string | No | 'kmer' (default), 'protein_alignment' or 'nucleotide_alignment'. |
| `maxEValue` | number | No | Maximum E-value, alignment methods only (default 1e-6). |
| `compositionBasedStatistics` | integer | No | BLASTP -comp_based_stats (0-3, default 2), method 'protein_alignment' only. |
| `dust` | boolean | No | BLASTN DUST soft masking of the query, method 'nucleotide_alignment' only (default true). |

A Gene is `{ id, genomeId, start, end, strand, sequence }`.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | `{ gene1Id, gene2Id, identity, coverage, alignmentLength }` |

## Errors

None (empty gene lists yield an empty result).

## Examples

### Example 1: Two mutual best hits

**User Prompt:**
> Find orthologs between two genomes whose genes have identical sequences pairwise.

**Expected Tool Call:**
```json
{
  "tool": "find_orthologs",
  "arguments": { "genome1Genes": [ { "id": "a1", "genomeId": "G1", "start": 0, "end": 14, "strand": "+", "sequence": "ACGTACGTACGTAC" }, { "id": "a2", "genomeId": "G1", "start": 0, "end": 16, "strand": "+", "sequence": "TTTTGGGGCCCCAAAA" } ], "genome2Genes": [ { "id": "b1", "genomeId": "G2", "start": 0, "end": 14, "strand": "+", "sequence": "ACGTACGTACGTAC" }, { "id": "b2", "genomeId": "G2", "start": 0, "end": 16, "strand": "+", "sequence": "TTTTGGGGCCCCAAAA" } ] }
}
```

**Response:**
```json
{ "items": [ { "gene1Id": "a1", "gene2Id": "b1", "identity": 1.0, "coverage": 1.0 }, { "gene1Id": "a2", "gene2Id": "b2", "identity": 1.0, "coverage": 1.0 } ] }
```
Identical sequences give Jaccard identity and coverage 1.0.

## Performance

- **Time Complexity:** O(|G1|·|G2|) similarity comparisons.
- **Space Complexity:** O(|G1|·|G2|).

## See Also

- [find_reciprocal_best_hits](find_reciprocal_best_hits.md)
- [find_syntenic_blocks](find_syntenic_blocks.md)
- [compare_genomes](compare_genomes.md)

> Nucleotide pairs of 50 nt or more must also be significant: BLASTN-style E-value ≤ 1e-6 (11-mer seed, ungapped segment, +2/−3), so chance 5-mer overlap of long genes is not a hit.
