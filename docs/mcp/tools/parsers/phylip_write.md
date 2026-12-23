# phylip_write

Write aligned sequences to a PHYLIP file as Biopython's writers do. Sequences must have one length; names that coincide after cleaning and 10-character truncation are an error. Creates or overwrites the file.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Parsers |
| **Tool Name** | `phylip_write` |
| **Method ID** | `SequenceIO.ToPhylip` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Writes aligned sequences to a PHYLIP file as the Biopython writers do: names trimmed, `[](),` removed, `:;` replaced by `|`, truncated to ten characters (not in `relaxed`). Unequal lengths and names that coincide after truncation are errors.

## Core Documentation Reference

- Source: [SequenceIO.Alignment.cs#L178](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.IO/SequenceIO.Alignment.cs#L178)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `filePath` | string | Yes | File path to write PHYLIP output |
| `sequences` | array | Yes | Aligned sequences {name, sequence}, all of the same length |
| `format` | string | No | Layout: 'interleaved' (default), 'sequential' (one line per sequence), or 'relaxed' (full names) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `filePath` | string | File written |
| `sequencesWritten` | integer | Sequences |
| `alignmentLength` | integer | Sites |

## Errors

| Code | Message |
|------|---------|
| 1001 | filePath cannot be null or empty |
| 1002 | Sequences cannot be null or empty |
| 1003 | Invalid format |
| 1004 | PHYLIP: <violation> |

## Examples

### Example 1

**Expected Tool Call:**
```json
{
  "tool": "phylip_write",
  "arguments": {
    "filePath": "/data/out.phy",
    "sequences": [
      {
        "name": "Human",
        "sequence": "ACGTACGTACGT"
      },
      {
        "name": "Chimp",
        "sequence": "ACGTACGAACAT"
      }
    ]
  }
}
```

**Response:**
```json
{
  "filePath": "/data/out.phy",
  "sequencesWritten": 2,
  "alignmentLength": 12
}
```

## See Also

- [phylip_parse](phylip_parse.md)
