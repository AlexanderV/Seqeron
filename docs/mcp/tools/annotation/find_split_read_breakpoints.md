# find_split_read_breakpoints

Detect two-sided SV breakpoints (deletion, duplication, inversion, insertion, translocation) from split alignments with the DELLY short-read split-read method.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_split_read_breakpoints` |
| **Method ID** | `StructuralVariantAnalyzer.FindSplitReadBreakpoints` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Port of the split-read stage of DELLY 2.8.5 (Rausch et al. 2012). Every alignment record of a read yields
junctions (soft/hard clips and large CIGAR indels); the junctions of one read are paired by read offset, clip
side and strand, and the pairs of each class are clustered. Positions are VCF-style (the base left of the
breakend). `quality` is the mean mapping quality, `supportingReads` the number of templates. Duplicate,
QC-failed and unmapped records are ignored.

With `referenceSequences` (and `sequence` on the primary records) DELLY's consensus assembly and re-alignment
follow (`StructuralVariantAnalyzer.AssembleSplitReadBreakpoints`): the split reads of each cluster are multiply
aligned, the consensus is split-aligned to the reference, and only confirmed breakpoints are returned, at base
resolution, with `assemblies[]` (consensus, homology, inserted bases, REF/ALT of indels up to 1000 bp).
`quality` is then the median MAPQ, `supportingReads` the number of distinct assembled sequences, and positions are
DELLY's `POS` / precise end (for a deletion, `position2` is the first reference base after the deleted segment).

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.SplitReads.cs#L399](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.SplitReads.cs#L399)
- Algorithm: [Breakpoint_Detection.md](../../../algorithms/StructuralVar/Breakpoint_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `alignments` | array | Yes | Records `{ readName, flag, chromosome, position, mappingQuality, cigar, sequence? }` |
| `minClipLength` | integer | No | Clips must be longer than this (default 25) |
| `minReferenceSeparation` | integer | No | CIGAR indels and breakend separation must exceed this (default 25) |
| `maxReadSeparation` | integer | No | Maximum read-offset gap between paired junctions (default 40) |
| `minSupport` | integer | No | Minimum supporting templates (default and floor 2) |
| `minMappingQuality` | integer | No | Minimum mapping quality (default 1) |
| `chromosomeOrder` | array | No | Reference order; unlisted chromosomes follow in ordinal order |
| `referenceSequences` | object | No | Chromosome name to sequence; enables assembly |
| `maxReadsPerBreakpoint` | integer | No | Reads assembled per breakpoint (default 20, DELLY `-p`) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `breakpoints[]` | object | chromosome1/2, position1/2, strand1/2, supportingReads, quality, type, insertionLength |
| `assemblies[]` | object or null | homologyLength, insertionLength, confidenceInterval, alignmentQuality, consensus, consensusBreakpoint, referenceAllele, alternateAllele |

## Errors

| Code | Message |
|------|---------|
| 1001 | alignments cannot be null |
| 1001 | Invalid CIGAR |
| 1001 | No reference sequence for a chromosome of the records |

## Examples

### Example 1: Deletion supported by two split reads

```json
{"alignments": [{"readName": "r1", "flag": 0, "chromosome": "c1", "position": 9900, "mappingQuality": 60, "cigar": "100M50S"}, {"readName": "r1", "flag": 2048, "chromosome": "c1", "position": 15000, "mappingQuality": 60, "cigar": "100H50M"}, {"readName": "r2", "flag": 0, "chromosome": "c1", "position": 9910, "mappingQuality": 40, "cigar": "90M60S"}, {"readName": "r2", "flag": 2048, "chromosome": "c1", "position": 15000, "mappingQuality": 40, "cigar": "90H60M"}]}
```

**Response:**
```json
{"breakpoints": [{"chromosome1": "c1", "position1": 9999, "strand1": "+", "chromosome2": "c1", "position2": 14999, "strand2": "-", "supportingReads": 2, "quality": 50, "type": "Deletion"}]}
```

## Performance

- **Time Complexity:** O(n log n) for the junction sort; clique growth is quadratic within a cluster
- **Space Complexity:** O(n); assembly adds O(reads² x length²) time and O(consensus x window) memory per breakpoint

## See Also

- [find_split_reads](find_split_reads.md) - one-sided soft-clip junctions
- [cluster_split_reads](cluster_split_reads.md) - clustering of one-sided junctions
- [cluster_discordant_pairs](cluster_discordant_pairs.md) - read-pair evidence
