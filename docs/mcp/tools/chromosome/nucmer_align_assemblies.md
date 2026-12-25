# nucmer_align_assemblies

MUMmer 4 nucmer alignment of assembly 2 (query) against assembly 1 (reference): MUM anchors (or all maximal exact matches with `maxMatch`), mgaps clusters and postnuc anchor extension producing delta alignment records with real identity, similarity, error counts and delta-encoded indels.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `nucmer_align_assemblies` |
| **Method ID** | `GenomeAssemblyAnalyzer.NucmerAlign` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Per query record, the clusters of every reference record are sorted by their first reference start (libstdc++ `std::sort`, so equal starts order as in the binary; verified against real MUMmer 3.23) and extended as `merge_syntenys::extendClusters`: consecutive matches of a cluster are joined by MUMmer's anti-diagonal affine-gap aligner (match +3, mismatch -7, gap open -10, extend -7, break length `-b` 200, nodes more than 3*`-b` below the best are trimmed); each cluster end is extended towards the closest/best neighbouring cluster or as far as the score allows (`optimize = false` = `--nooptimize`: stop at the sequence end); alignments reaching a neighbour are fused; shadowed clusters are removed (`simplify = false` = `--nosimplify`). Error counts come from `parseDelta`. Coordinates are 1-based inclusive, `queryStart > queryEnd` = reverse strand; `identity` = (total - errors)/total*100 with total = |referenceEnd - referenceStart| + 1 + number of negative deltas. Non-ACGT symbols never seed anchors; `--maxmatch` is not offered. Port of mummer4/mummer `src/tigr/postnuc.cc`, `sw_align.cc`, `delta.cc`, `delta-filter.cc` (Marcais et al. 2018, PLoS Comput Biol 14:e1005944).

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.AnchorExtension.cs#L159](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.AnchorExtension.cs#L159)
- Algorithm doc: [Assembly_Comparison.md](../../algorithms/Assembly/Assembly_Comparison.md) section 6.4

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly1` | array | Yes | array |
| `assembly2` | array | Yes | array |
| `minMatch` | integer | No | default 20 |
| `minCluster` | integer | No | default 65 |
| `maxGap` | integer | No | default 90 |
| `diagonalFactor` | number | No | default 0.12 |
| `diagonalDifference` | integer | No | default 5 |
| `breakLength` | integer | No | default 200 |
| `extend` | boolean | No | default True |
| `optimize` | boolean | No | default True |
| `simplify` | boolean | No | default True |
| `minAlignment` | integer | No | default 0 |
| `banded` | boolean | No | default False |
| `uniqueInBoth` | boolean | No | default False |
| `forwardOnly` | boolean | No | Use only the forward strand of the query sequences (nucmer -f/--forward); conflicts with reverseOnly. (default: false) |
| `reverseOnly` | boolean | No | Use only the reverse complement of the query sequences (nucmer -r/--reverse); conflicts with forwardOnly. (default: false) |
| `maxMatch` | boolean | No | nucmer `--maxmatch`: all maximal exact matches regardless of uniqueness (`findMEM_each`); conflicts with `uniqueInBoth`. (default: false) |
| `samFormat` | string | No | `none` (default), `short` (nucmer `--sam-short`) or `long` (`--sam-long`: SEQ and MD tag); the SAM text is returned in `sam`. |
| `samProgramVersion` | string | No | Version written in the `@PG` line (default `4.0.0`). |
| `shadowScanIncludesFirstAlignment` | boolean | No | `false` (default) = MUMmer 4.0.1 `isShadowedCluster`, whose backwards scan never visits alignment 0; `true` = MUMmer 3.23 (scan includes it; no duplicate block for clusters shadowed only by the first alignment). Observable only with `simplify = true`. |
| `includeAnchors` | boolean | No | Also return the exact-match anchors nucmer finds before clustering (anchors field): reference, query, referenceStart and queryStart (1-based; queryStart on the searched strand, i.e. on the reverse complement when reverse is true), length, reverse; match type and strands follow uniqueInBoth / maxMatch / forwardOnly / reverseOnly and minMatch. Method `GenomeAssemblyAnalyzer.FindNucmerAnchors`. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items[]` | array | `{ reference, query, referenceLength, queryLength, referenceStart, referenceEnd, queryStart, queryEnd, errors, similarityErrors, nonAlphas, delta[], isReverse, alignmentLength, identity, similarity }`. |
| `sam` | string or null | SAM text (nucmer `--sam-short` / `--sam-long`: `@HD`, `@SQ`, `@PG` header; per alignment flag 0x10 reverse / 0x800 hard-clipped, MAPQ 30 or 10, CIGAR, NM, long: SEQ and MD) when `samFormat` is `short` / `long`; otherwise null. |
| `anchors` | array or null | With `includeAnchors`: {reference, query, referenceStart, queryStart, length, reverse}; otherwise null. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Assembly 1 cannot be null |
| 1002 | Assembly 2 cannot be null |
| 1003 | minMatch and minCluster must be positive |
| 1004 | maxGap, diagonalDifference and minAlignment must be non-negative |
| 1005 | Diagonal factor must be non-negative |
| 1006 | Break length must be between 1 and 10000 |

## References

- [GenomeAssemblyAnalyzer.NucmerAlign](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.AnchorExtension.cs#L159)
- [find_syntenic_blocks_assemblies](find_syntenic_blocks_assemblies.md)
