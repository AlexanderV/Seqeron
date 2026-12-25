# compare_genomes

End-to-end comparative-genomics pipeline for two gene sets.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `compare_genomes` |
| **Method ID** | `ComparativeGenomics.CompareGenomes` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Runs the full comparative pipeline over two gene sets: reciprocal-best-hit (RBH)
ortholog detection, syntenic-block identification, rearrangement detection, and
summary statistics. Returns the syntenic blocks, ortholog pairs, rearrangement
events, the fraction of collinear genes (MCScanX), the number of conserved (core) genes,
and each genome's specific (dispensable) gene count. The core/dispensable partition
follows Tettelin et al. (2005); orthology is by RBH (Moreno-Hagelsieb & Latimer 2008).

`minCoverage`, `maxEValue` and `dust` set the ortholog search; `maxGap`, `syntenyMaxEValue` and `overlapWindow` are MCScanX `MAX_GAPS`, `E_VALUE` and `OVERLAP_WINDOW`. `orthologMethod: pairs` takes `orthologPairs` (`{ gene1Id, gene2Id, identity?, coverage?, alignmentLength? }`, e.g. the co-orthologs of an InParanoid group); when a pair has no identity, block identity is null (the echoed pair shows 0).

## Core Documentation Reference

- Source: [ComparativeGenomics.cs#L1339](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs#L1339)
- Evidence: `docs/Evidence/COMPGEN-COMPARE-001-Evidence.md`

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome1Genes` | object[] | Yes | Genes of genome 1. |
| `genome2Genes` | object[] | Yes | Genes of genome 2. |
| `minOrthologIdentity` | number | No | Minimum 5-mer Jaccard similarity of a 'kmer' reciprocal best hit (default 0.3); not used by the other methods. |
| `minSyntenicBlockSize` | integer | No | MCScanX MATCH_SIZE for synteny blocks (default 5); blocks also need E-value below syntenyMaxEValue. |
| `orthologMethod` | string | No | Ortholog detection: 'kmer' (default; alignment-free RBH, closely related nucleotide genes), 'alignment' (protein sequences: Smith-Waterman bit-score RBH), 'nucleotide_alignment' (nucleotide sequences: BLASTN bit-score RBH, DUST) or 'pairs' (use orthologPairs). |
| `circularChromosomes` | string[] | No | genomeId values that are circular chromosomes (default: all linear). |
| `compositionBasedStatistics` | integer | No | BLASTP -comp_based_stats of the protein search, orthologMethod 'alignment' only: 0 plain BLOSUM62, 1 composition-based statistics, 2 conditional compositional matrix adjustment (default, as blastp), 3 unconditional adjustment. |
| `minCoverage` | number | No | Minimum coverage of an ortholog pair, computed orthologs only (default 0.5). |
| `maxEValue` | number | No | Maximum E-value of an ortholog hit, alignment methods only (default 1e-6). |
| `dust` | boolean | No | BLASTN DUST soft masking, orthologMethod 'nucleotide_alignment' only (default true). |
| `maxGap` | integer | No | MCScanX MAX_GAPS: maximum intervening genes between synteny anchors (default 25). |
| `syntenyMaxEValue` | number | No | MCScanX E_VALUE of a syntenic block (default 1e-5). |
| `overlapWindow` | integer | No | MCScanX OVERLAP_WINDOW for anchor collapsing (default 5). |
| `orthologPairs` | object[] | No | Ortholog pairs to use with orthologMethod 'pairs', one-to-one or many-to-many (e.g. from InParanoid groups). Block identity is null when a pair has no identity. |
| `searchAlgorithm` | string | No | Protein search, orthologMethod 'alignment' only: 'blastp_sw_tback' (default), 'blastp' or 'exhaustive'. |

Each **Gene** is `{ id, genomeId, start, end, strand, sequence? }`.

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `syntenicBlocks` | array | Syntenic blocks between the two genomes; `identity` = mean identity of the block's ortholog pairs (5-mer Jaccard for `kmer`, alignment identity for the alignment methods) |
| `orthologs` | array | RBH ortholog gene pairs |
| `rearrangements` | array | Detected rearrangement events |
| `overallSynteny` | number | Distinct genes of both genomes in blocks / all genes of both genomes |
| `conservedGenes` | integer | Number of core genes (RBH ortholog pairs) |
| `genomeSpecificGenes1` | integer | Dispensable genes unique to genome 1 |
| `genomeSpecificGenes2` | integer | Dispensable genes unique to genome 2 |

## Errors

| Code | Message |
|------|---------|
| 1001 | Genome must contain at least one gene |

## Examples

### Example 1: One shared + one unique each → core/dispensable partition

**User Prompt:**
> Compare two genomes that share one gene and each have one unique gene.

**Expected Tool Call (sequences abbreviated):**
```json
{
  "tool": "compare_genomes",
  "arguments": {
    "genome1Genes": [
      { "id": "a0", "genomeId": "G1", "start": 0,   "end": 60,  "strand": "+", "sequence": "<shared>" },
      { "id": "a1", "genomeId": "G1", "start": 100, "end": 160, "strand": "+", "sequence": "<unique1>" }
    ],
    "genome2Genes": [
      { "id": "c0", "genomeId": "G2", "start": 0,   "end": 60,  "strand": "+", "sequence": "<shared>" },
      { "id": "c1", "genomeId": "G2", "start": 100, "end": 160, "strand": "+", "sequence": "<unique2>" }
    ]
  }
}
```

**Response (partition fields):**
```json
{ "conservedGenes": 1, "genomeSpecificGenes1": 1, "genomeSpecificGenes2": 1 }
```
The shared gene is core; each unique gene is dispensable to its genome (Tettelin 2005).

### Example 2: Disjoint content → no core

Two genomes with mutually dissimilar genes give
`{ "conservedGenes": 0, "genomeSpecificGenes1": 2, "genomeSpecificGenes2": 2 }`.

## Performance

- **Time Complexity:** O(n·m) pairwise gene comparison for RBH.

## See Also

- [find_orthologs](find_orthologs.md)
- [find_syntenic_blocks](find_syntenic_blocks.md)
- [calculate_ani](calculate_ani.md)
