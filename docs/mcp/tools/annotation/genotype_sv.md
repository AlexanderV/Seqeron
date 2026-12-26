# genotype_sv

Genotype a structural variant from supporting-read counts.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `genotype_sv` |
| **Method ID** | `StructuralVariantAnalyzer.GenotypeSV` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Genotypes with the Bayesian model of SVTyper (`bayes_gt`): probability of an alternate read 0.001 / 0.5 / 0.9
for 0/0, 0/1, 1/1 (0.01 / 0.2 / 1/3 for duplications). `quality` is GQ = min(200, floor(10 x log10 likelihood
difference between the two best genotypes)). `refReads + altReads` = 0 gives `./.` (SVTyper); `totalReads` is informational.

## Core Documentation Reference

- Source: [StructuralVariantAnalyzer.cs#L1844](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs#L1844)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sv` | object | Yes | Structural variant to genotype |
| `refReads` | integer | Yes | Reference-supporting reads (≥ 0) |
| `altReads` | integer | Yes | Alternate-supporting reads (≥ 0) |
| `totalReads` | integer | No | Depth at the locus (≥ 0, default 0); not used by the genotype model |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `genotype` | string | `0/0`, `0/1`, `1/1`, or `./.` |
| `quality` | number | Genotype quality (capped at 200) |

## Errors

| Code | Message |
|------|---------|
| 1001 | sv cannot be null |
| 1001 | refReads/altReads/totalReads must be non-negative (ArgumentOutOfRangeException) |

## Examples

### Example 1: Heterozygous

10 ref / 10 alt of 20 total → `0/1`, quality 44.

**Response:**
```json
{ "genotype": "0/1", "quality": 44 }
```

### Example 2: Homozygous reference

20 ref / 0 alt → `0/0`, quality 60:

**Response:**
```json
{ "genotype": "0/0", "quality": 60 }
```

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## See Also

- [filter_svs](filter_svs.md) — filter SVs before genotyping
- [annotate_svs](annotate_svs.md) — annotate SVs with genes
