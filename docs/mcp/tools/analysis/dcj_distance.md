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

**Unequal gene content:** genes without an ortholog are removed from both genomes before the comparison and no
insertion or deletion is counted (this is not the DCJ-indel distance). `detect_rearrangements` with
`includeUnsharedGenes` lists them.

## Core Documentation Reference

- Source: [ComparativeGenomics.Dcj.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Dcj.cs)
- [Algorithm](../../../algorithms/Comparative_Genomics/Genome_Rearrangement_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome1Genes` | array of gene | Yes | Genes of genome 1 in chromosomal order |
| `genome2Genes` | array of gene | Yes | Genes of genome 2 in chromosomal order |
| `orthologMap` | object | Yes | genome-1 gene id → genome-2 gene id (one-to-one) |
| `circularChromosomes` | array of string | No | `genomeId` values of circular chromosomes (both genomes) |
| `includeScenario` | boolean | No (false) | Return one optimal sorting scenario |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `distance` | integer | DCJ distance |
| `scenario` | array or null | `distance` operations: `type`, `cut`, `joined` (extremities by genome-2 gene id, e.g. `"A_h\|B_t"`, `"A_t\|telomere"`), `genome` (chromosomes after the operation) |

The scenario is one of the optimal ones (greedy, Bergeron et al. 2006, Algorithm 2). Intermediate genomes may contain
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
- Scenario: O(n·d).

## See Also

- [detect_rearrangements](detect_rearrangements.md) — breakpoints and unshared gene segments
- [reversal_distance](reversal_distance.md) — reversals only, one linear chromosome
