# filter_svs

Filter structural variants by quality, support, and length.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `filter_svs` |
| **Method ID** | `StructuralVariantAnalyzer.FilterSVs` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Keeps structural variants whose quality is at least `minQuality`, whose supporting-read count is at least
`minSupport`, and whose length is within `[minLength, maxLength]`. All conditions must hold; translocations have no length and are not subjected to the length bounds.
Quality and support are on the scale of the producing method (BreakDancer score, read counts, CNV probe or
window counts), so those two filters are off unless a cutoff is given.

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.cs#L1662](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs#L1662)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | Structural variants to filter |
| `minQuality` | number | No | Minimum quality on the producing method's scale (default 0: no filter) |
| `minSupport` | integer | No | Minimum supporting reads / probes (default 0: no filter) |
| `minLength` | integer | No | Minimum SV length (default 50 bp, the indel/SV boundary; Alkan et al. 2011) |
| `maxLength` | integer | No | Maximum SV length (default: unbounded, 2147483647) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants` | array | Structural variants passing all filters |

## Errors

| Code | Message |
|------|---------|
| 1001 | variants cannot be null |

## Examples

### Example 1: Default thresholds

SVs of at least 50 bp pass, whatever their quality and support.

### Example 2: Relaxed thresholds

Lowering `minLength` lets shorter calls through.

## Performance

- **Time Complexity:** O(n) for n SVs
- **Space Complexity:** O(k) for k passing SVs

## See Also

- [merge_overlapping_svs](merge_overlapping_svs.md) — merge SV calls
- [genotype_sv](genotype_sv.md) — genotype a filtered SV
