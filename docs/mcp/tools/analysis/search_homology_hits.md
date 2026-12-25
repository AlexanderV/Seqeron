# search_homology_hits

All-hit protein or nucleotide search of genes against genes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `search_homology_hits` |
| **Method ID** | `ComparativeGenomics.SearchProteinHits / SearchNucleotideHits` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Search of every query gene against a database of genes, returning all hits (bit score, E-value, lengths, spans, identities, columns). method 'protein' (default): as blastp (BLOSUM62, 11+k gaps, composition-based statistics), searchAlgorithm 'blastp_sw_tback' (default: word-seeded, Smith-Waterman final alignment, blastp -use_sw_tback), 'blastp' (word-seeded, X-drop, every HSP) or 'exhaustive' (every pair aligned by Smith-Waterman; slow). 'nucleotide': heuristic, word-seeded (11-mers), as blastn -task blastn (+2/-3, gap 5/2, both strands, DUST). The hits feed find_reciprocal_best_hits (method 'hits') and find_inparanoid_groups.

## Core Documentation Reference

- Source: [ComparativeGenomics.Orthology.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Orthology.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `queries` | object[] | Yes | Query genes (with sequence). |
| `database` | object[] | Yes | Database genes (with sequence). |
| `method` | string | No | 'protein' (default) or 'nucleotide'. |
| `maxEValue` | number | No | Maximum E-value (BLAST default 10). |
| `compositionBasedStatistics` | integer | No | BLASTP -comp_based_stats (0-3, default 2), method 'protein' only. |
| `dust` | boolean | No | BLASTN DUST soft masking of the query, method 'nucleotide' only (default true). |
| `searchAlgorithm` | string | No | Protein search, method 'protein' only: 'blastp_sw_tback' (default), 'blastp' or 'exhaustive'. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | Hits grouped by query in input order, by decreasing bit score: `{ queryId, subjectId, bitScore, eValue, queryLength, subjectLength, queryMatchSpan, subjectMatchSpan, queryMatchLength, subjectMatchLength, identities, alignmentColumns, queryStart, subjectStart }` (starts 0-based) |

## Errors

- Unknown method (expected 'protein' or 'nucleotide').
- comp_based_stats is 0, 1, 2 or 3.
- Unknown searchAlgorithm.

## See Also

- [find_reciprocal_best_hits](find_reciprocal_best_hits.md)
- [find_inparanoid_groups](find_inparanoid_groups.md)
