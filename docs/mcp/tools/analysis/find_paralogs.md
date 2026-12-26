# find_paralogs

Within-genome paralog pairs (mutual best hits).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_paralogs` |
| **Method ID** | `ComparativeGenomics.FindParalogs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Within-genome paralog pairs: genes that are each other's best 5-mer Jaccard hit inside the same genome. Reports only the closest mutual relative and cannot separate in-paralogs from out-paralogs (use find_inparanoid_groups with a second species). Requires Gene.sequence populated; gene ids unique.

## Core Documentation Reference

- Source: [ComparativeGenomics.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genes` | object[] | Yes | Genes of one genome (with sequence). |
| `minIdentity` | number | No | Minimum 5-mer Jaccard identity (default 0.3). |
| `minCoverage` | number | No | Minimum coverage (default 0.5). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | `{ gene1Id, gene2Id, identity, coverage, alignmentLength }`, each unordered pair once |

## Errors

- Two genes with a sequence have the same id.

## Examples

### Two identical genes and one unrelated gene

```json
{"tool": "find_paralogs", "arguments": {"genes": [{"id": "p1", "genomeId": "G", "start": 0, "end": 16, "strand": "+", "sequence": "ACGTACGTTGCATGCA"}, {"id": "p2", "genomeId": "G", "start": 0, "end": 16, "strand": "+", "sequence": "ACGTACGTTGCATGCA"}, {"id": "p3", "genomeId": "G", "start": 0, "end": 16, "strand": "+", "sequence": "TTTTTTTTTTGGGGGG"}]}}
```

```json
{"items": [{"gene1Id": "p1", "gene2Id": "p2", "identity": 1.0, "coverage": 1.0, "alignmentLength": 16}]}
```

## See Also

- [find_inparanoid_groups](find_inparanoid_groups.md)
- [find_orthologs](find_orthologs.md)
