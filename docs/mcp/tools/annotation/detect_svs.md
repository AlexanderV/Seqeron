# detect_svs

Call structural variants from the mapped read pairs of one or several paired-end libraries (BreakDancerMax).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `detect_svs` |
| **Method ID** | `StructuralVariantAnalyzer.DetectSVs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of BreakDancerMax (Chen et al. 2009). Give ALL mapped pairs of each library: concordant pairs set the score
background and the copy number. Each library has its own insert-size mean and standard deviation. A call reports
position, size estimate, Phred-scaled score, supporting pairs, per-library (or per-BAM) support and copy number, and
the allele frequency. With `mapq1`/`mapq2` a mate is used only if its quality is greater than `minMappingQuality`
(pass the `AM` tag value where the aligner writes one).

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs)
- Algorithm: [SV_Detection.md](../../../algorithms/StructuralVar/SV_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `libraries` | array | Yes | `{ readPairs[], meanInsertSize (400), insertSizeStdDev (50), matePair, name?, bamFile?, minMappingQuality? }`; a read pair is `{ readId, chr1, pos1, strand1, chr2, pos2, strand2, insertSize, mapq1?, mapq2? }` |
| `cutoffSd` | number | No | Anomaly cutoff in standard deviations (default 3) |
| `clusterDistance` | integer | No | Window d (default: derived as BreakDancer does) |
| `minSupport` | integer | No | Minimum supporting pairs (default 2) |
| `minScore` | integer | No | Scores above this are reported (default 30; negative keeps all) |
| `readLength` | integer | No | Read length, 0 if unknown (default 0) |
| `coveredReferenceLength` | integer | No | Covered reference length (default: derived) |
| `minRegionLength` | integer | No | Minimum region length (default 7) |
| `useFisher` | boolean | No | Fisher combination across libraries (default false) |
| `minMappingQuality` | integer | No | Mapping-quality threshold (default 35) |
| `transchromosomalOnly` | boolean | No | Only interchromosomal pairs (default false) |
| `perLibraryCopyNumber` | boolean | No | Columns per library instead of per `bamFile` (default false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants[]` | object | The fields of a structural variant (as `cluster_discordant_pairs`), plus `libraries[] { library, supportingPairs, copyNumber? }` and `alleleFrequency?` |

`copyNumber` and `alleleFrequency` are null when no concordant read lies between the two regions, for a call from a
single region and for interchromosomal calls.

## Errors

| Code | Message |
|------|---------|
| 1001 | libraries cannot be null |
| 1001 | A library has no readPairs |
| 1001 | Give mapq1 and mapq2 for every read pair of a library, or for none |
| 1001 | Two libraries are named alike |

## Examples

### Example 1: One deletion, three pairs

```json
{"libraries": [{"readPairs": [{"readId": "r0", "chr1": "chr1", "pos1": 1000, "strand1": "+", "chr2": "chr1", "pos2": 6000, "strand2": "-", "insertSize": 5000}, {"readId": "r1", "chr1": "chr1", "pos1": 1010, "strand1": "+", "chr2": "chr1", "pos2": 6010, "strand2": "-", "insertSize": 5000}, {"readId": "r2", "chr1": "chr1", "pos1": 1020, "strand1": "+", "chr2": "chr1", "pos2": 6020, "strand2": "-", "insertSize": 5000}]}]}
```

**Response:**
```json
{"variants": [{"id": "SV1", "chromosome": "chr1", "start": 1020, "end": 6000, "type": "Deletion", "length": 4600, "quality": 66, "supportingReads": 3, "sizeEstimate": 4600, "libraries": [{"library": "lib1", "supportingPairs": 3, "copyNumber": null}], "alleleFrequency": null}]}
```

## Performance

- **Time Complexity:** O(n log n)
- **Space Complexity:** O(n)

## See Also

- [find_discordant_pairs](find_discordant_pairs.md) - pair classification
- [cluster_discordant_pairs](cluster_discordant_pairs.md) - the same region linking on discordant pairs only
- [find_split_read_breakpoints](find_split_read_breakpoints.md) - split-read evidence
