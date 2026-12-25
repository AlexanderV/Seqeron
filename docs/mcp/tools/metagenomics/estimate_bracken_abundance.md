# estimate_bracken_abundance

Bracken (est_abundance.py) re-estimation: reads Kraken left above the target level are redistributed to the taxa below by Bayes' rule over the database's k-mer distribution. Supply exactly one of kmerDistribution (from build_bracken_distribution) or kmerDistributionText (the content of a database<L>mers.kmer_distrib file).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `estimate_bracken_abundance` |
| **Method ID** | `MetagenomicsAnalyzer.EstimateBrackenAbundance` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Bracken abundance re-estimation (`est_abundance.py`): abundance table and re-estimated report.

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.Bracken.cs#L218](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.Bracken.cs#L218)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `directReads` | object[] | Yes | Reads Kraken assigned directly to each taxon (not clade counts); unique taxon ids. |
| `taxonomy` | object[] | Yes | Taxonomy tree nodes (id, name, rank, parent id); the root is self-parented. |
| `kmerDistribution` | object[] | No | K-mer distribution records. |
| `kmerDistributionText` | string | No | Content of a Bracken kmer_distrib file (header line included). |
| `level` | string | No | Level code D, K, P, C, O, F, G, S, optionally with a sub-level number such as S1 (default S); "auto" = deepest level with at least threshold reads (bracken -e). |
| `threshold` | integer | No | Minimum clade reads of a taxon at the level (default 10). |

## Output Schema

| Field | Type |
|-------|------|
| `level` | string |
| `abundances[].taxonId` | number |
| `abundances[].name` | string |
| `abundances[].level` | string |
| `abundances[].krakenAssignedReads` | number |
| `abundances[].addedReads` | number |
| `abundances[].newEstimatedReads` | number |
| `abundances[].fractionTotalReads` | number |
| `report[].percent` | number |
| `report[].cladeReads` | number |
| `report[].directReads` | number |
| `report[].level` | string |
| `report[].taxonId` | number |
| `report[].depth` | number |
| `report[].name` | string |
| `readsBelowThreshold` | number |
| `distributedReads` | number |
| `undistributedReads` | number |

## Errors

Both or neither distribution input, duplicate or unknown taxon ids, negative counts, an invalid level and a level without reads are rejected.

## Example

**User Prompt:**
> Re-estimate species abundances from my Kraken counts.

**Expected Tool Call:**
```json
{"tool": "estimate_bracken_abundance", "arguments": {"directReads": [{"taxonId": 10, "reads": 100}, {"taxonId": 100, "reads": 30}, {"taxonId": 101, "reads": 10}], "taxonomy": [{"id": 1, "name": "root", "rank": "no rank", "parentId": 1}, {"id": 2, "name": "Bacteria", "rank": "superkingdom", "parentId": 1}, {"id": 10, "name": "G", "rank": "genus", "parentId": 2}, {"id": 100, "name": "A", "rank": "species", "parentId": 10}, {"id": 101, "name": "B", "rank": "species", "parentId": 10}], "kmerDistributionText": "mapped_taxid\tgenome_taxids:kmers_mapped:total_genome_kmers\n10\t100:20:100 101:40:100\n100\t100:80:100\n101\t101:60:100\n"}}
```

**Response:**
```json
{"level": "S", "abundances": [{"taxonId": 100, "name": "A", "level": "S", "krakenAssignedReads": 30, "addedReads": 52, "newEstimatedReads": 82, "fractionTotalReads": 0.5857142857142857}, {"taxonId": 101, "name": "B", "level": "S", "krakenAssignedReads": 10, "addedReads": 47, "newEstimatedReads": 57, "fractionTotalReads": 0.40714285714285714}], "report": [{"percent": 100, "cladeReads": 140, "directReads": 0, "level": "R", "taxonId": 1, "depth": 0, "name": "root"}, {"percent": 100, "cladeReads": 140, "directReads": 0, "level": "D", "taxonId": 2, "depth": 1, "name": "Bacteria"}, {"percent": 100, "cladeReads": 140, "directReads": 0, "level": "G", "taxonId": 10, "depth": 2, "name": "G"}, {"percent": 59.2436974789916, "cladeReads": 82, "directReads": 82, "level": "S", "taxonId": 100, "depth": 3, "name": "A"}, {"percent": 40.7563025210084, "cladeReads": 57, "directReads": 57, "level": "S", "taxonId": 101, "depth": 3, "name": "B"}], "readsBelowThreshold": 0, "distributedReads": 100, "undistributedReads": 0}
```

The 100 genus reads are divided 52 : 47 (truncated, as Bracken prints them) between species A and B.
