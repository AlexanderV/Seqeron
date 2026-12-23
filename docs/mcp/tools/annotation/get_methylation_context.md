# get_methylation_context

Methylation context of one cytosine.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `get_methylation_context` |
| **Method ID** | `EpigeneticsAnalyzer.GetMethylationContext` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Methylation context (CpG, CHG or CHH; Bismark rules) of the cytosine at a 0-based position, on the supplied strand or (reverseStrand) on the opposite strand, where index is the position of the G. null when it is not a cytosine or the context is incomplete or contains non-ACGT letters.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L248](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L248)
- Algorithm: [Methylation_Analysis.md](../../../algorithms/Epigenetics/Methylation_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Forward-strand DNA sequence |
| `index` | integer | Yes | 0-based position on the forward strand |
| `reverseStrand` | boolean | No | Classify the cytosine of the complementary strand (default false) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `context` | string or null | CpG, CHG, CHH or null |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1001 | index must lie inside the sequence |

## Examples

### Example 1: Bottom-strand CpG

**Request:**
```json
{"sequence": "ACGT", "index": 2, "reverseStrand": true}
```

**Response:**
```json
{"context": "CpG"}
```

## Performance

- **Time Complexity:** O(1)

## See Also

- [find_methylation_sites](find_methylation_sites.md)
