# dcj_distance

Double-cut-and-join (DCJ) distance between two signed genomes, with an optional optimal sorting scenario.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `dcj_distance` |
| **Method ID** | `ComparativeGenomics.CalculateDcjDistance` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Minimum number of double-cut-and-join operations that transform genome 1 into genome 2,
`d = N − (C + I/2)` (Bergeron, Mixtacki & Stoye 2006; N common genes, C cycles and I odd paths of the adjacency graph).
The DCJ operation (Yancopoulos, Attie & Friedberg 2005) covers inversions, translocations, fusions, fissions,
circularizations, linearizations, excisions and integrations; a transposition or block interchange costs 2.
`genomeId` names the chromosome; any number of linear and circular chromosomes may be mixed.

**Unequal gene content:** by default genes without an ortholog are removed from both genomes before the comparison and
no insertion or deletion is counted. With `countIndels` the DCJ-indel distance is returned (Braga, Willing & Stoye
2010/2011): inserting or deleting one contiguous segment of unshared genes costs one operation, and
`d = d_DCJ + Σλ − recombinations`. No duplicated genes; intermediate genomes may contain circular chromosomes.

## Core Documentation Reference

- Source: [ComparativeGenomics.Dcj.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Dcj.cs), [ComparativeGenomics.DcjIndel.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.DcjIndel.cs)
- [Algorithm](../../../algorithms/Comparative_Genomics/Genome_Rearrangement_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome1Genes` | array of gene | Yes | Genes of genome 1 in chromosomal order |
| `genome2Genes` | array of gene | Yes | Genes of genome 2 in chromosomal order |
| `orthologMap` | object | Yes | genome-1 gene id → genome-2 gene id (one-to-one) |
| `circularChromosomes` | array of string | No | `genomeId` values of circular chromosomes (both genomes) |
| `includeScenario` | boolean | No (false) | Return one optimal sorting scenario |
| `countIndels` | boolean | No (false) | DCJ-indel distance and scenario for unequal gene content |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `distance` | integer | DCJ distance, or DCJ-indel distance with `countIndels` |
| `scenario` | array or null | `distance` operations: `type`, `cut`, `joined` (extremities by genome-2 gene id, e.g. `"A_h\|B_t"`, `"A_t\|telomere"`), `genome` (chromosomes after the operation), `segment` (genes removed / added by a `Deletion` / `Insertion`, else null) |

The scenario is one of the optimal ones (greedy, Bergeron et al. 2006, Algorithm 2; with `countIndels`, Braga's
Algorithm 5.1, which uses the fewest DCJs among optimal scenarios; unshared genes of genome 1 are named by their
genome-1 ids). Intermediate genomes may contain
circular chromosomes even when both inputs are linear. Its size grows with genes × distance.

## Errors

| Code | Message |
|------|---------|
| 1001 | Genome 1 must contain at least one gene |
| 1001 | Genome 2 must contain at least one gene |
| 1001 | Ortholog map cannot be null |
| 1001 | Orthologous markers must be one-to-one |

## Examples

### Example 1: Fusion of two chromosomes

**User Prompt:**
> How many DCJ operations turn chromosomes (a) and (b) into one chromosome (a b)?

**Expected Tool Call:**
```json
{
  "tool": "dcj_distance",
  "arguments": {
    "genome1Genes": [
      { "id": "a", "genomeId": "c1", "start": 0, "end": 10, "strand": "+" },
      { "id": "b", "genomeId": "c2", "start": 0, "end": 10, "strand": "+" }
    ],
    "genome2Genes": [
      { "id": "A", "genomeId": "d1", "start": 0, "end": 10, "strand": "+" },
      { "id": "B", "genomeId": "d1", "start": 20, "end": 30, "strand": "+" }
    ],
    "orthologMap": { "a": "A", "b": "B" },
    "includeScenario": true
  }
}
```

**Response:**
```json
{ "distance": 1, "scenario": [ { "type": "Fusion", "cut": ["A_h|telomere", "B_t|telomere"], "joined": ["A_h|B_t"], "genome": [ { "genes": [ { "geneId": "A", "strand": "+" }, { "geneId": "B", "strand": "+" } ], "isCircular": false } ] } ] }
```

## Performance

- Distance: O(n).
- Scenario: O(n·d); with `countIndels` polynomial (about seconds for 1,000 genes).

## See Also

- [detect_rearrangements](detect_rearrangements.md) — breakpoints and unshared gene segments
- [reversal_distance](reversal_distance.md) — reversals only, one linear chromosome
