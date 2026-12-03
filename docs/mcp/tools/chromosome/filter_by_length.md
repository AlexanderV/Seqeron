# filter_by_length

Keeps, in input order, the sequences with minLength <= length <= maxLength (both bounds inclusive, as QUAST --min-contig and seqkit seq -m/-M); length counts every character, N included. A minimum above the maximum yields nothing.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `filter_by_length` |
| **Method ID** | `GenomeAssemblyAnalyzer.FilterByLength` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Keeps, in input order, the sequences with minLength <= length <= maxLength (both bounds inclusive, as QUAST --min-contig and seqkit seq -m/-M); length counts every character, N included. A minimum above the maximum yields nothing.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.cs#L3151](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs#L3151)
- Algorithm: [Assembly Statistics](../../../algorithms/Assembly/Assembly_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | array<object> | Yes | Sequences (id, sequence). |
| `minLength` | integer | No | Minimum length, inclusive (default 0). (default: 0) |
| `maxLength` | integer | No | Maximum length, inclusive (default int.MaxValue). (default: 2147483647) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `items` | array<object> | Kept sequences `{id, sequence}` in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequences cannot be null |

## Examples

### Example 1: Length 2..4

**Tool Call:**
```json
{
  "tool": "filter_by_length",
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
    ],
    "minLength": 2,
    "maxLength": 4
  }
}
```

**Response:**
```json
{
  "items": [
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

- QUAST `--min-contig` (`len(seq) >= min_contig`); `seqkit seq -m/-M`.
- [sort_by_length](sort_by_length.md)
