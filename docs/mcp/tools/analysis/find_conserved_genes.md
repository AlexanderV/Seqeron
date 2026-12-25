# find_conserved_genes

Gene conservation of one strain in another (Tettelin et al. 2005).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_conserved_genes` |
| **Method ID** | `ComparativeGenomics.FindConservedGenesFromAlignments` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

A gene of strain A is conserved in strain B if at least one of three searches produced an alignment with at least 50%
identity over at least 50% of the protein / gene length: protein vs proteins (`ssearch`), gene DNA vs genome DNA
(`fasta`), protein vs translated genome DNA (`tfasty`). The tool applies this rule to the tabular output of the searches.
The `ssearch` search can also be run by the tool itself (`otherProteins`, a port of ssearch36 36.3.8i: BLOSUM50, gap cost
10 + 2k, E() <= 10; for fewer than 500 library proteins E() and bit scores come from shuffles with a fixed seed, while
`ssearch36` seeds them from the clock). The `fasta` search can be run by the tool too (`otherGenome`, a port of the
DNA search of fasta36 36.3.8i: both strands, +5/-4, gap cost 12 + 4k, E() < 2; fewer than 250 library pieces take E()
from shuffles with a fixed seed). With `otherGenome` the `tfasty` search of the proteins is run as well (a port of
tfasty36 36.3.8i: both strands translated, BLOSUM50, gap cost 12 + 2k, frameshift 20, changed nucleotide 24, E() < 2;
shuffles with a fixed seed for fewer than 250 library pieces). For one strain pair:

```
ssearch36 -m 8 A.faa B.faa          > proteinVsProteins
fasta36   -m 8 A.genes.fna B.genome.fna > geneVsGenome
tfasty36  -m 8 A.faa B.genome.fna   > proteinVsGenome
```

The genome searches find genes that are present in strain B's DNA but were not predicted as genes there.

## Core Documentation Reference

- Source: [ComparativeGenomics.Tettelin.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Tettelin.cs)
- [Genome_Comparison](../../../algorithms/Comparative_Genomics/Genome_Comparison.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteins` | array of Gene | Yes | Proteins of strain A (`sequence` = amino acids; a trailing `*` is not counted) |
| `genes` | array of Gene | Yes | ORFs of strain A (`sequence` = DNA), same ids |
| `proteinVsProteins` | string | No | `-m 8` rows of search (i) |
| `geneVsGenome` | string | No | `-m 8` rows of search (ii) |
| `proteinVsGenome` | string | No | `-m 8` rows of search (iii) |
| `minPercentIdentity` | number | No | Default 50 |
| `minCoverage` | number | No | Default 0.5 (aligned query span / query length) |
| `otherProteins` | array of Gene | No | Proteins of strain B: run search (i) here and add its alignments |
| `otherGenome` | array of Gene | No | Genome sequences of strain B (`sequence` = DNA, IUPAC letters): run searches (ii) and (iii) here and add their alignments |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | `{ geneId, conserved, searches }` |
| `conservedGenes` | integer | Number of conserved genes |

## Errors

No queries, a repeated or empty-sequence gene, a row that is not 12-column `-m 8`, a row whose query is not a listed
gene, or coordinates outside the query are argument / format errors.

## Examples

### Example 1: A gene found only by the DNA search

**User Prompt:**
> Which of these genes of strain A are conserved in strain B, given my FASTA results?

**Expected Tool Call:**
```json
{
  "tool": "find_conserved_genes",
  "arguments": {
    "proteins": [ { "id": "g", "genomeId": "A", "start": 0, "end": 30, "strand": "+", "sequence": "MKVLAWGHST" } ],
    "genes": [ { "id": "g", "genomeId": "A", "start": 0, "end": 33, "strand": "+", "sequence": "ATGAAAGTTCTGGCTTGGGGTCACTCTACCTAA" } ],
    "geneVsGenome": "g\tB\t60.00\t17\t7\t0\t17\t1\t101\t117\t1e-3\t20.0"
  }
}
```

**Response:**
```json
{ "items": [ { "geneId": "g", "conserved": true, "searches": ["GeneVsGenome"] } ], "conservedGenes": 1 }
```

## Performance

- **Time Complexity:** O(genes + alignment rows).

## See Also

- [compare_genomes](compare_genomes.md)
- [find_reciprocal_best_hits](find_reciprocal_best_hits.md)
