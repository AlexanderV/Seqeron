# promer_clusters_assemblies

The cluster half of MUMmer 4 promer (promer --nodelta, postpro -d): the mgaps clusters of protein matches between the six-frame translations of assembly 2 (query) and assembly 1 (reference), split per reference record and frame pair and sorted by first reference start, as the .cluster file lists them. Items give the amino-acid matches (1-based starts in the frame translation); clusterText is the .cluster file text (DNA starts, lengths x 3, gaps). Frames are +1..+3 / -1..-3. Same options and defaults as promer_align_assemblies.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `promer_clusters_assemblies` |
| **Method ID** | `GenomeAssemblyAnalyzer.FindPromerClusters` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The cluster half of MUMmer 4 promer (promer --nodelta, postpro -d): the mgaps clusters of protein matches between the six-frame translations of assembly 2 (query) and assembly 1 (reference), split per reference record and frame pair and sorted by first reference start, as the .cluster file lists them. Items give the amino-acid matches (1-based starts in the frame translation); clusterText is the .cluster file text (DNA starts, lengths x 3, gaps). Frames are +1..+3 / -1..-3. Same options and defaults as promer_align_assemblies.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Promer.cs#L139](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Promer.cs#L139)
- Algorithm: [Assembly Comparison](../../../algorithms/Assembly/Assembly_Comparison.md) section 6.7

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly1` | array | Yes | Assembly 1 sequences (reference). |
| `assembly2` | array | Yes | Assembly 2 sequences (query). |
| `minMatch` | integer | No | Minimum length of a single match in amino acids (promer -l; default 6; at least 2). (default: 6) |
| `minCluster` | integer | No | Minimum cluster length in amino acids (promer -c; default 20). (default: 20) |
| `maxGap` | integer | No | Maximum gap between adjacent matches of a cluster in amino acids (promer -g; default 30). (default: 30) |
| `diagonalFactor` | number | No | Diagonal difference separation factor (promer -d; default 0.11). (default: 0.11) |
| `maskLength` | integer | No | Maximum bookend masking length in amino acids (promer -m; default 8). (default: 8) |
| `uniqueInBoth` | boolean | No | Anchors unique in both the reference and the query frame (promer --mum). (default: false) |
| `maxMatch` | boolean | No | All maximal exact matches regardless of uniqueness (promer --maxmatch); conflicts with uniqueInBoth. (default: false) |
| `referencePath` | string | No | Reference path written on line 1 of the cluster text (default reference.fa). (default: "reference.fa") |
| `queryPath` | string | No | Query path written on line 1 of the cluster text (default query.fa). (default: "query.fa") |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ reference, query, referenceLength, queryLength, referenceFrame, queryFrame, matches[] { referenceStart, queryStart, length } }`: amino-acid starts in the frame translations. |
| `clusterText` | string | The promer `.cluster` file text (`postpro -d` `flushSyntenys`). |

## Errors

| Code | Message |
|------|---------|
| 4001 | Invalid argument (null input, out-of-range value, duplicate or empty record id, or an invalid option combination such as maxMatch with uniqueInBoth); the message names the parameter |

## References

- [GenomeAssemblyAnalyzer.FindPromerClusters](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.Promer.cs#L139)
- Sources: mummer4 `src/tigr/mgaps_main.cc`, `mgaps.hh`, `src/tigr/postpro.cc` (`flushSyntenys`); oracle `promer_oracle.py`.
