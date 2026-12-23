# clustal_parse

Parse a Clustal alignment (Biopython 'clustal'): CLUSTAL-compatible header, blocks of 'name sequence [count]' lines; residues are kept as written.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `clustal_parse` |
| **Method ID** | `SequenceIO.ParseClustal` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Parses a Clustal alignment (Biopython `clustal`): a CLUSTAL-compatible header, then blocks of `name sequence [residue count]` lines in the same order; conservation lines are skipped and residues are kept as written.

## Core Documentation Reference

- Source: [SequenceIO.Alignment.cs#L283](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/SequenceIO.Alignment.cs#L283)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `content` | string | Yes | Clustal format content to parse |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `entries` | array | name, sequence, length |
| `count` | integer | Number of sequences |

## Errors

| Code | Message |
|------|---------|
| 1001 | content cannot be null or empty |
| 1002 | Clustal: <violation> |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "clustal_parse",
  "arguments": {
    "content": "CLUSTAL W (1.83) multiple sequence alignment\n\ns1      ACGT-ACG\ns2      ACGTTACG\n        **** ***\n"
  }
}
```

**Response:**
```json
{
  "entries": [
    {
      "name": "s1",
      "sequence": "ACGT-ACG",
      "length": 8
    },
    {
      "name": "s2",
      "sequence": "ACGTTACG",
      "length": 8
    }
  ],
  "count": 2
}
```

## See Also

- [phylip_parse](phylip_parse.md)
