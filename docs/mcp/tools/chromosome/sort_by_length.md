# sort_by_length

Sorts sequences by length, descending by default; stable (equal lengths keep their input order).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `sort_by_length` |
| **Method ID** | `GenomeAssemblyAnalyzer.SortByLength` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Sorts sequences by length, descending by default; stable (equal lengths keep their input order).

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.cs#L3247](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L3247)
- Algorithm: [Assembly Statistics](../../../algorithms/Assembly/Assembly_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | array<object> | Yes | Sequences (id, sequence). |
| `descending` | boolean | No | Longest first (default true); false = shortest first. (default: true) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array<object> | Sorted sequences `{id, sequence}`; equal lengths keep their input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequences cannot be null |

## Examples

### Example 1: Longest first

**Tool Call:**
```json
{
  "tool": "sort_by_length",
  "arguments": {
    "sequences": [
      {
        "id": "a",
        "sequence": "ACGT"
      },
      {
        "id": "b",
        "sequence": "ACGTAC"
      },
      {
        "id": "c",
        "sequence": "AC"
      }
    ]
  }
}
```

**Response:**
```json
{
  "items": [
    {
      "id": "b",
      "sequence": "ACGTAC"
    },
    {
      "id": "a",
      "sequence": "ACGT"
    },
    {
      "id": "c",
      "sequence": "AC"
    }
  ]
}
```

## References

- LINQ `OrderByDescending` / `OrderBy` (stable).
- [filter_by_length](filter_by_length.md)
