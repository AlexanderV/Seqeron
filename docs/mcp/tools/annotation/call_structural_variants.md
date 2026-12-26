# call_structural_variants

Germline structural-variant calling and genotyping of one sample from short paired reads, as DELLY 2.8.5 `delly sr`.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `call_structural_variants` |
| **Method ID** | `StructuralVariantAnalyzer.CallStructuralVariants` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Paired-end clustering, split-read clustering with consensus assembly, merge of the two, genotyping from junction
reads / spanning pairs / read depth and DELLY's output filter (a call needs at least 2 variant-supporting reads or
pairs after genotyping). `breakpoint.position1` is VCF `POS`, `end` is `INFO/END`, `breakpoint.position2` is DELLY's
second coordinate (`POS2` of a translocation; for a precise deletion the first base after it). `breakpoint.quality`
is the VCF `QUAL`. Every locus is diploid (DELLY `--sex none`); one sample; no exclude regions.

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.DellyCall.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.DellyCall.cs)
- Algorithm: [Breakpoint_Detection.md, 5.1](../../../algorithms/StructuralVar/Breakpoint_Detection.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `alignments` | array | Yes | Records `{ readName, flag, chromosome, position, mappingQuality, cigar, sequence, mateChromosome?, matePosition?, templateLength? }` |
| `referenceSequences` | object | Yes | Chromosome name to sequence |
| `chromosomeOrder` | array | No | Reference order; unlisted chromosomes follow in ordinal order |
| `library` | object | No | `{ readLength, medianInsertSize, insertSizeMad }`; estimated from at least 1000 reads when omitted |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `calls[]` | object | breakpoint, precise, end, filter, paired-end and split-read support and MAPQ, CIPOS / CIEND, insertion and homology length, alignmentQuality, consensus, alleles, genotype, phredLikelihoods, genotypeQuality, genotypeFilter, reference / variant pairs and junction reads, read counts, copyNumber |

## Errors

| Code | Message |
|------|---------|
| 1001 | alignments / referenceSequences cannot be null |
| 1001 | Invalid CIGAR |
| 1001 | No reference sequence for a chromosome of the records |
| 1001 | Fewer than 1000 reads: the library cannot be estimated |

## Examples

### Example 1: No records, library given

```json
{"alignments": [], "referenceSequences": {}, "library": {"readLength": 100, "medianInsertSize": 400, "insertSizeMad": 10}}
```

**Response:**
```json
{"calls": []}
```

## Performance

- **Time Complexity:** O(R log R) for the scans, plus O(reads x probe x read length) for genotyping
- **Space Complexity:** O(R + chromosome length)

## See Also

- [find_split_read_breakpoints](find_split_read_breakpoints.md) - the split-read stage alone
- [genotype_sv](genotype_sv.md) - SVTyper genotype from read counts
