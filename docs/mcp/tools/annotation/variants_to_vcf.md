# variants_to_vcf

Format variants as VCF v4.2 lines (header + records). Insertions/deletions (allele `-`) require `referenceSequence`.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `variants_to_vcf` |
| **Method ID** | `VariantCaller.ToVcfLines` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Serializes variants into VCF v4.2 text: four header lines (`##fileformat`, `##source`, `##FORMAT` for GT,
`#CHROM…{sampleName}`) followed by the records. CHROM = `chromosome`, POS is 1-based, ID/QUAL/FILTER/INFO
are `.`, FORMAT is `GT`, genotype is haploid `1`. With `referenceSequence`, insertions and deletions are
padded with the preceding reference base (the following base at position 1) and records sharing a REF
base are combined; without it, variants with a `-` allele are rejected.

## Core Documentation Reference

- Source: [VariantCaller.cs#L398](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantCaller.cs#L398)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `variants` | array | Yes | — | Variants to serialize |
| `chromosome` | string | No | chr1 | CHROM value for column 1 |
| `sampleName` | string | No | SAMPLE | Sample column name in the header |
| `referenceSequence` | string | No | — | Reference the variants were called against (required for indels) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `lines` | array | VCF lines: 4 header lines then the records |

## Errors

| Code | Message |
|------|---------|
| 1001 | Variants cannot be null |

## Examples

### Example 1: Single SNP

A `G>T` SNP at 0-based position 2 → VCF POS 3.

**Response:**
```json
{ "lines": [ "##fileformat=VCFv4.2", "##source=Seqeron.Genomics", "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE", "chr1\t3\t.\tG\tT\t.\t.\t.\tGT\t1" ] }
```

### Example 2: Insertion

`T` inserted before index 3 with `referenceSequence` = `ATGCAT` → `POS=3 REF=G ALT=GT`.

## Performance

- **Time Complexity:** O(variants)
- **Space Complexity:** O(variants)

## See Also

- [call_variants](call_variants.md) - Produce the variants to serialize
- [parse_vcf_variant](parse_vcf_variant.md) - Build a variant from VCF fields
