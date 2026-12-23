# find_indels

Detect insertions and deletions (indels) between two DNA sequences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_indels` |
| **Method ID** | `VariantCaller.FindIndels` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Globally aligns the query against the reference with affine gap costs (as `call_variants`) and returns
the insertions and deletions. One variant per contiguous inserted or deleted block; insertions use `-` as
`referenceAllele` and the whole inserted block as `alternateAllele`, deletions the reverse. `position`
is 0-based.

## Core Documentation Reference

- Source: [VariantCaller.cs#L204](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantCaller.cs#L204)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference DNA sequence |
| `query` | string | Yes | Query DNA sequence |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants` | array | `{ position, referenceAllele, alternateAllele, type, queryPosition }` per indel |

## Errors

| Code | Message |
|------|---------|
| 1001 | Reference cannot be null or empty |
| 1001 | Query cannot be null or empty |

## Examples

### Example 1: Insertion

`ATGCAT` vs `ATGTCAT` → one `Insertion` of `T` at position 3.

**Response:**
```json
{ "variants": [ { "position": 3, "referenceAllele": "-", "alternateAllele": "T", "type": "Insertion", "queryPosition": 3 } ] }
```

### Example 2: Deletion

`ATGTCAT` vs `ATGCAT` → one `Deletion` of `T` at position 3.

**Response:**
```json
{ "variants": [ { "position": 3, "referenceAllele": "T", "alternateAllele": "-", "type": "Deletion", "queryPosition": 3 } ] }
```

## Performance

- **Time Complexity:** O(n·m) global alignment
- **Space Complexity:** O(n·m)

## See Also

- [find_insertions](find_insertions.md) - Insertions only
- [find_deletions](find_deletions.md) - Deletions only
- [call_variants](call_variants.md) - All variant types
