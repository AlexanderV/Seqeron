# find_insertions

Detect only insertions between two DNA sequences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `find_insertions` |
| **Method ID** | `VariantCaller.FindInsertions` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Globally aligns the query against the reference with affine gap costs (as `call_variants`) and returns
the insertions. One variant per contiguous inserted or deleted block; insertions use `-` as
`referenceAllele` and the whole inserted block as `alternateAllele`, deletions the reverse. `position`
is 0-based.

## Core Documentation Reference

- Source: [VariantCaller.cs#L188](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantCaller.cs#L188)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reference` | string | Yes | Reference DNA sequence |
| `query` | string | Yes | Query DNA sequence |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `variants` | array | `{ position, referenceAllele, alternateAllele, type, queryPosition }` per insertion |

## Errors

| Code | Message |
|------|---------|
| 1001 | Reference cannot be null or empty |
| 1001 | Query cannot be null or empty |

## Examples

### Example 1: Single inserted base

`ATGCAT` vs `ATGTCAT` → one insertion of `T` at position 3 (`referenceAllele` = `-`).

**Response:**
```json
{ "variants": [ { "position": 3, "referenceAllele": "-", "alternateAllele": "T", "type": "Insertion", "queryPosition": 3 } ] }
```

### Example 2: Substitution-only input

`ATGCATGC` vs `ATGAATGC` → no insertions.

## Performance

- **Time Complexity:** O(n·m) global alignment
- **Space Complexity:** O(n·m)

## See Also

- [find_deletions](find_deletions.md) - Deletions only
- [find_indels](find_indels.md) - Insertions and deletions
- [call_variants](call_variants.md) - All variant types
