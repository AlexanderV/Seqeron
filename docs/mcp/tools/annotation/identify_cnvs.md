# identify_cnvs

Convert copy-number segments into deletion / duplication SVs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `identify_cnvs` |
| **Method ID** | `StructuralVariantAnalyzer.IdentifyCNVs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Turns copy-number segments whose copy number differs from `normalCopyNumber` and whose length is at least
`minLength` into structural variants: **Deletion** when the copy number is below baseline, **Duplication**
when above. Each CNV carries an `id` (`CNV1`, `CNV2`, …), its span, its length `End − Start + 1`, and the segment probe
count as both quality and supporting reads (no published per-call quality exists for this rule). Baseline or short segments are skipped.

With `ploidy` or `sampleSex` the baseline is the copy number expected for each chromosome (CNVkit `export vcf`):
the ploidy on autosomes; chrX ploidy (female) or ⌊ploidy/2⌋ (male); chrY 0 (female) or ⌊ploidy/2⌋ (male).

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `segments` | array | Yes | Copy-number segments |
| `normalCopyNumber` | integer | No | Diploid baseline copy number (default 2) |
| `minLength` | integer | No | Minimum segment length to emit (default 0: every non-baseline segment, as CNVkit `export vcf`) |
| `ploidy` | number | No | Ploidy of the sample cells, >= 1; replaces `normalCopyNumber` |
| `sampleSex` | string | No | `female` or `male`; sets the expected copies of chrX / chrY |
| `diploidParXGenome` | string | No | `grch37` or `grch38`; requires `sampleSex` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants[]` | object | CNVs (id, chromosome, span, type, length, quality, supportingReads) |

## Errors

| Code | Message |
|------|---------|
| 1001 | segments cannot be null |
| 1002 | invalid ploidy / sampleSex / PAR build, or ploidy / sampleSex together with a non-default normalCopyNumber |

## Examples

### Example 1: Deletion and duplication

A CN-1 (19,001 bp) and a CN-4 (30,001 bp) segment become a Deletion and a Duplication.

### Example 2: Baseline only

A CN-2 baseline segment yields nothing:

**Response:**
```json
{ "variants": [] }
```

## Performance

- **Time Complexity:** O(n) for n segments
- **Space Complexity:** O(k) for k CNVs

## See Also

- [segment_copy_number](segment_copy_number.md) — produce the segments
- [annotate_svs](annotate_svs.md) — annotate CNVs with genes
