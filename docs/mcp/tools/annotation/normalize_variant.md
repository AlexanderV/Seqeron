# normalize_variant

Normalize a variant: trim shared suffix/prefix and, when referenceSequence is given, left-align indels (Tan et al. 2015, as bcftools norm); classifies type. With sequenceStart above 1, fails if the alignment reaches the start of the window.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `normalize_variant` |
| **Method ID** | `VariantAnnotator.NormalizeVariant` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Without a reference the alleles are trimmed (suffix, then prefix). With a reference the indel is also left-aligned
and returned VCF-padded; the reference allele must match the sequence.

## Core Documentation Reference

- Source: [VariantAnnotator.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantAnnotator.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosome` | string | Yes | Chromosome / contig identifier |
| `position` | integer | Yes | 1-based genomic position of the reference allele |
| `reference` | string | Yes | Reference allele (`-` = empty) |
| `alternate` | string | Yes | Alternate allele (`-` = empty) |
| `referenceSequence` | string | No | Forward-strand reference; enables left-alignment |
| `sequenceStart` | integer | No | Position of its first base (default 1) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variant` | object | Normalized `{ chromosome, position, reference, alternate, type, ... }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Chromosome cannot be null or empty |
| 1001 | Reference allele cannot be null or empty |
| 1001 | Alternate allele cannot be null or empty |
| 1001 | The reference allele does not match the reference sequence |
| 1001 | Left alignment reaches the start of the reference window (supply a sequence that starts further upstream) |

## Examples

### Example 1: Common suffix trimmed

`ACG`/`ATG` at position 100 → the shared `G` suffix is trimmed, leaving `C`/`T` at position 101
(SNV).

**Response:**
```json
{ "variant": { "chromosome": "chr1", "position": 101, "reference": "C", "alternate": "T", "type": "SNV" } }
```

### Example 2: Already-minimal SNV

`A`/`T` at position 100 → unchanged.

## Performance

- **Time Complexity:** O(allele length)
- **Space Complexity:** O(allele length)

## See Also

- [classify_variant](classify_variant.md) - Classify a (ref, alt) pair
- [parse_vcf_variant](parse_vcf_variant.md) - Build a variant from VCF fields
