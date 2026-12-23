# generate_random_rna

Random RNA sequence with a target GC content.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `generate_random_rna` |
| **Method ID** | `RnaSecondaryStructure.GenerateRandomRna` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Each position is G or C with total probability `gcContent` (half each) and A or U with probability 1 − `gcContent` (half each). With `seed` the output is deterministic (`System.Random(seed)`, the seeded library overload); without it the sequence is non-deterministic. `gcContent` outside [0, 1] (or NaN) is rejected.

## Core Documentation Reference

- Source: [RnaSecondaryStructure.cs#L2545](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs#L2545)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `length` | integer | Yes | Sequence length (>= 0) |
| `gcContent` | number | No | Target GC fraction in [0, 1], default 0.5 |
| `seed` | integer | No | Seed for reproducible output |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string | Random sequence over A, C, G, U |

## Errors

| Code | Message | When |
|------|---------|------|
| 1002 | capacity ('{value}') must be a non-negative value. | length < 0 |
| 1002 | gcContent must be in [0, 1]. | gcContent outside [0, 1] or NaN |
| 1002 | Array dimensions exceeded supported range. | length near 2147483647 (exceeds the largest array) |

## Examples

### Example 1: All-GC

```json
{ "tool": "generate_random_rna", "arguments": { "length": 8, "gcContent": 1.0, "seed": 1 } }
```

**Response:** `{ "sequence": "…" }` — 8 characters, all G or C.

## Performance

- **Time Complexity:** O(1)
- **Space Complexity:** O(1)

## See Also

- [rna_mfe_structure](rna_mfe_structure.md)
- [rna_partition_function](rna_partition_function.md)
