# find_inparanoid_groups

InParanoid ortholog groups with in-paralogs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `find_inparanoid_groups` |
| **Method ID** | `ComparativeGenomics.FindInParanoidGroups / FindInParanoidGroupsFromHits` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

InParanoid ortholog groups with in-paralogs and confidence values for two proteomes (Remm et al. 2001; rules and defaults of InParanoid 4.1), optionally with an outgroup. By default the four searches are run here (InParanoid's two-pass BLASTP settings, database size 5,000,000, word-seeded blastp, non-overlapping HSPs of a pair summed). Alternatively pass all four hit lists (hitsAB, hitsBA, hitsAA, hitsBB, per query in decreasing score order, e.g. from search_homology_hits or BLASTP; HSPs with queryStart and subjectStart are summed per pair as InParanoid does); the gene sequences are then not needed. Bootstrap values are not computed.

## Core Documentation Reference

- Source: [ComparativeGenomics.Orthology.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Orthology.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `speciesA` | object[] | Yes | Proteins of species A (sequence = amino acids; list order breaks ties). |
| `speciesB` | object[] | Yes | Proteins of species B. |
| `outgroup` | object[] | No | Outgroup proteins (built-in search only). |
| `hitsAB` | object[] | No | Precomputed hits A→B. |
| `hitsBA` | object[] | No | Precomputed hits B→A. |
| `hitsAA` | object[] | No | Precomputed hits A→A, including self hits. |
| `hitsBB` | object[] | No | Precomputed hits B→B, including self hits. |
| `hitsAOutgroup` | object[] | No | Precomputed hits A→outgroup (with precomputed hits only). |
| `hitsBOutgroup` | object[] | No | Precomputed hits B→outgroup (with precomputed hits only). |
| `bitScoreCutoff` | number | No | Minimum bit score (default 40). |
| `sequenceOverlapCutoff` | number | No | Minimum fraction of both sequences covered by the match span (default 0.5). |
| `segmentCoverageCutoff` | number | No | Minimum fraction of both sequences covered by aligned segments (default 0.25). |
| `confidenceCutoff` | number | No | Minimum in-paralog confidence (default 0.05). |
| `groupOverlapCutoff` | number | No | Groups are merged above this confidence (default 0.5). |
| `greyZone` | number | No | Score difference treated as equal (default 0). |
| `outgroupCutoff` | number | No | A seed pair is rejected when an outgroup hit beats it by more than this many bits (default 50). |
| `twoPassBlast` | boolean | No | InParanoid $blast_two_passes for the built-in search (default true). |
| `searchAlgorithm` | string | No | Built-in search: 'blastp' (default, every HSP, as InParanoid), 'blastp_sw_tback' or 'exhaustive'. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array | Groups by decreasing seed score: `{ score, seedA, seedB, membersA, membersB }`, members `{ geneId, confidence }` |

## Errors

- Species A / B must contain at least one protein.
- Give all of hitsAB, hitsBA, hitsAA and hitsBB, or none.
- Ids of one species are not unique.

## Examples

### Two identical copies in species A

```json
{"tool": "find_inparanoid_groups", "arguments": {"speciesA": [{"id": "a1", "genomeId": "A", "start": 0, "end": 79, "strand": "+", "sequence": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ"}, {"id": "a2", "genomeId": "A", "start": 0, "end": 79, "strand": "+", "sequence": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ"}], "speciesB": [{"id": "b1", "genomeId": "B", "start": 0, "end": 79, "strand": "+", "sequence": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQ"}]}}
```

## See Also

- [search_homology_hits](search_homology_hits.md)
- [find_paralogs](find_paralogs.md)
- [compare_genomes](compare_genomes.md)
