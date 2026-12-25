# build_bracken_distribution

Build the Bracken k-mer distribution of a Kraken database (bracken-build): every read-length window of every reference genome is classified as Kraken would classify that read; per (classified taxon, genome taxon) the number of windows and the genome's total.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `build_bracken_distribution` |
| **Method ID** | `MetagenomicsAnalyzer.BuildBrackenKmerDistribution` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Builds the Bracken k-mer distribution of a Kraken database (`kmer2read_distr` + `generate_kmer_distribution.py`).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.Bracken.cs#L71](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.Bracken.cs#L71)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `referenceGenomes` | object[] | Yes | The database's reference sequences (taxon id + nucleotide sequence). |
| `kmerDatabase` | object[] | Yes | Canonical-k-mer→taxon-id database built from them (build_kmer_database). |
| `taxonomy` | object[] | Yes | Taxonomy tree nodes (id, name, rank, parent id); the root is self-parented. |
| `k` | integer | No | k-mer length of the database (default 31). |
| `readLength` | integer | No | Read length of the samples to be re-estimated, >= k (default 100). |

## Output Schema

| Field | Type |
|-------|------|
| `items[].mappedTaxonId` | number |
| `items[].genomeTaxonId` | number |
| `items[].mappedKmers` | number |
| `items[].totalKmers` | number |

## Errors

A reference taxon that is not in the taxonomy, k <= 0 or a read length below k is rejected.

## Example

**User Prompt:**
> Build the Bracken distribution of my database for 6-base reads.

**Expected Tool Call:**
```json
{"tool": "build_bracken_distribution", "arguments": {"referenceGenomes": [{"taxonId": 100, "sequence": "ACGGTCAGGCATAC"}, {"taxonId": 101, "sequence": "ACGGTCAGTTGCAA"}], "kmerDatabase": [{"kmer": "ACGG", "taxonId": 10}, {"kmer": "ACCG", "taxonId": 10}, {"kmer": "GACC", "taxonId": 10}, {"kmer": "GTCA", "taxonId": 10}, {"kmer": "CTGA", "taxonId": 10}, {"kmer": "CAGG", "taxonId": 100}, {"kmer": "AGGC", "taxonId": 100}, {"kmer": "GGCA", "taxonId": 100}, {"kmer": "ATGC", "taxonId": 100}, {"kmer": "CATA", "taxonId": 100}, {"kmer": "ATAC", "taxonId": 100}, {"kmer": "ACTG", "taxonId": 101}, {"kmer": "AACT", "taxonId": 101}, {"kmer": "CAAC", "taxonId": 101}, {"kmer": "GCAA", "taxonId": 101}, {"kmer": "TGCA", "taxonId": 101}], "taxonomy": [{"id": 1, "name": "root", "rank": "no rank", "parentId": 1}, {"id": 2, "name": "Bacteria", "rank": "superkingdom", "parentId": 1}, {"id": 10, "name": "G", "rank": "genus", "parentId": 2}, {"id": 100, "name": "A", "rank": "species", "parentId": 10}, {"id": 101, "name": "B", "rank": "species", "parentId": 10}], "k": 4, "readLength": 6}}
```

**Response:**
```json
{"items": [{"mappedTaxonId": 10, "genomeTaxonId": 100, "mappedKmers": 3, "totalKmers": 9}, {"mappedTaxonId": 10, "genomeTaxonId": 101, "mappedKmers": 3, "totalKmers": 9}, {"mappedTaxonId": 100, "genomeTaxonId": 100, "mappedKmers": 6, "totalKmers": 9}, {"mappedTaxonId": 101, "genomeTaxonId": 101, "mappedKmers": 6, "totalKmers": 9}]}
```

Each genome has 9 windows of 6 bases; 3 of them are classified to the genus and 6 to the species.
