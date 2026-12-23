# vcf_filter

Filter VCF variants by type, quality, chromosome or region, or PASS status.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `vcf_filter` |
| **Method ID** | `VcfParser.Filter*` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Filters VCF variants using multiple optional criteria. All filters can be combined. Useful for selecting specific variant types, high-quality calls, or variants from specific chromosomes.

## Core Documentation Reference

- Source: [VcfParser.cs#L539](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/VcfParser.cs#L539)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `content` | string | Yes | - | VCF format content to filter |
| `variantType` | string | No | - | Keep records with any ALT allele of the type: 'snp', 'mnp', 'indel', 'insertion', 'deletion', 'complex', 'symbolic' (as `bcftools view -v`) |
| `chrom` | string | No | - | Filter by chromosome name (exact, case-sensitive) |
| `minQuality` | number | No | - | Minimum quality score |
| `passOnly` | boolean | No | false | Only include PASS variants |
| `start` | integer | No | - | Region start (1-based, inclusive); requires `chrom` |
| `end` | integer | No | - | Region end (1-based, inclusive); requires `chrom` |
| `regionsOverlap` | string | No | 'record' | As `bcftools view -r --regions-overlap`: 'record' (1): the record's span (REF, `END`, `SVLEN`, gVCF `LEN`) overlaps the region; 'pos' (0): POS inside; 'variant' (2): overlap after the leading bases shared by REF and all ALTs |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `records` | array | List of filtered VCF records |
| `passedCount` | integer | Number of records that passed filters |
| `totalCount` | integer | Total number of input records |
| `passedPercentage` | number | Percentage of records that passed |

## Examples

### Example 1: Filter SNPs only

**Expected Tool Call:**
```json
{
  "tool": "vcf_filter",
  "arguments": {
    "content": "...",
    "variantType": "snp"
  }
}
```

### Example 2: High-quality PASS variants

**Expected Tool Call:**
```json
{
  "tool": "vcf_filter",
  "arguments": {
    "content": "...",
    "minQuality": 30,
    "passOnly": true
  }
}
```

### Example 3: Combine filters

**Expected Tool Call:**
```json
{
  "tool": "vcf_filter",
  "arguments": {
    "content": "...",
    "variantType": "snp",
    "chrom": "chr1",
    "passOnly": true
  }
}
```

### Example 4: Deletions and SVs overlapping a region

**Expected Tool Call:**
```json
{
  "tool": "vcf_filter",
  "arguments": {
    "content": "...",
    "chrom": "chr1",
    "start": 1000,
    "end": 2000,
    "regionsOverlap": "record"
  }
}
```

## See Also

- [vcf_parse](vcf_parse.md) - Parse VCF content
- [vcf_statistics](vcf_statistics.md) - Calculate variant statistics
